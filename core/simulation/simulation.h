/** @file
 * Construct and evolve a gravitational system with independent solver and recording state.
 */
#pragma once

#include "core/simulation/views/access.h"
#include "core/simulation/views/physical_simulation.h"

#include "core/ode/base/ode_fixed.h"
#include "core/simulation/recording/recorder.h"
#include "core/simulation/trajectory/trajectory.h"
#include "core/system/system.h"

#include "integrator.h"
#include "run.h"
#include "simulation_options.h"

#include <atomic>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <type_traits>
#include <utility>

namespace astro::nbody
{
namespace detail
{
/** Copies start independent runs. Moves transfer the active recording identity. */
struct run_identity
{
    /// Allocate a process-local identity for a new recording session.
    static std::uint64_t next() noexcept
    {
        static std::atomic<std::uint64_t> counter{1};
        return counter.fetch_add(1, std::memory_order_relaxed);
    }

    std::uint64_t value = next();

    /// Transfer this recording identity and leave the moved-from instance inactive.
    std::uint64_t release() noexcept
    {
        return std::exchange(value, 0);
    }

    /// Issue a unique identity for this simulation.
    run_identity() = default;
    /// Give the copied simulation a fresh recording identity.
    run_identity(const run_identity &) noexcept : run_identity()
    {
    }
    /// Move the session identity and invalidate the old token.
    run_identity(run_identity &&other) noexcept : value(other.release())
    {
    }

    /// Replace the current session identity while guarding against self-assignment.
    run_identity &operator=(const run_identity &other) noexcept
    {
        if (this != &other)
        {
            value = next();
        }
        return *this;
    }

    /// Replace the current session identity while guarding against self-assignment.
    run_identity &operator=(run_identity &&other) noexcept
    {
        if (this != &other)
        {
            value = other.release();
        }
        return *this;
    }
};
} // namespace detail

/** Share initial conditions and gravity settings. Each run owns its solver and clock. */
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
class simulation
{
  public:
    /** Start from the system's initial state using the supplied solver settings. */
    simulation(std::shared_ptr<const nbody::system<real>> system, Solver solver, std::type_identity_t<real> t0 = 0);

    /// Resolve a method against the immutable source before initializing its solver.
    simulation(std::shared_ptr<const nbody::system<real>> source, method<Solver> spec, real epoch = 0)
        : simulation(source, spec.template bind<real>(checked_units(source)), epoch) {}

    /// Advance one accepted step, resolving a typed step in simulation units.
    void step()
    {
        solver_.step(forces_);
    }
    /// Advance one accepted step, resolving a typed step in simulation units.
    void step(real dt)
    {
        solver_.step(forces_, dt);
    }
    /// Advance one accepted step, resolving a typed step in simulation units.
    void step(time_input dt)
    {
        step(system().time_value(dt));
    }
    /// Advance for a duration using the selected endpoint policy.
    void solve(time_input span)
    {
        solve(system().time_value(span));
    }
    /// Advance by the requested number of accepted steps.
    void solve_steps(std::size_t steps)
    {
        solver_.solve_steps(forces_, steps);
    }
    /// Advance for a duration using the selected endpoint policy.
    void solve(real duration)
    {
        solver_.solve(forces_, duration);
    }

    /** Fixed methods can choose how to handle a partial final step. */
    void solve(real duration, ode::endpoint_policy policy)
        requires std::derived_from<Solver, ode::ode_fixed<Solver, real>>
    {
        solver_.solve(forces_, duration, policy);
    }

    /// Advance for a duration using the selected endpoint policy.
    void solve(time_input span, ode::endpoint_policy policy)
        requires std::derived_from<Solver, ode::ode_fixed<Solver, real>>
    {
        solve(system().time_value(span), policy);
    }

    /// Attach an observer without changing later runs or retaining a stream in the solver.
    template <class Reporter> [[nodiscard]] auto report(Reporter reporter) &
    {
        return detail::reported_run(*this, std::move(reporter));
    }

    /// Integrate silently and return an owning trajectory.
    [[nodiscard]] trajectory<real> run(time_input span, run_options options = {});

    /** Exact-horizon solve with an observer called before each accepted state is copied. */
    [[nodiscard]] trajectory<real> profile(real duration, record_options options, auto &&observe)
    {
        recorder<real> capture(std::move(options));
        auto history = start_recording(capture);
        record_run(capture, history, [&](auto &accepted) {
            auto sample = [&] {
                observe();
                accepted();
            };
            solve_observed(duration, sample, ode::endpoint_policy::exact);
        });
        return history;
    }

    /**
     * Record a duration into a new trajectory.
     *
     * This overload owns its cadence. Use a shared recorder to continue one cadence across
     * several segments. Every duration-based overload takes the endpoint policy last:
     *
     *   exact               shorten the final step to land on the target
     *   fixed_step_nearest  stop at the closest full step (default for fixed solvers)
     *   fixed_step_before   stop at the last full step at or before the target
     *   fixed_step_after    stop at the first full step at or after the target
     *
     * Adaptive solvers always use exact and throw std::invalid_argument for any other policy.
     */
    [[nodiscard]] trajectory<real> record(real span, record_options options = {},
                                          std::optional<ode::endpoint_policy> endpoint = {})
    {
        recorder<real> capture(std::move(options));
        return record(span, capture, endpoint);
    }

    /// Capture a fixed number of accepted steps using the recorder cadence.
    [[nodiscard]] trajectory<real> record_steps(std::size_t steps, record_options options = {})
    {
        recorder<real> capture(std::move(options));
        return record_steps(steps, capture);
    }

    /// Capture a duration from the current epoch using the requested sampling policy.
    [[nodiscard]] trajectory<real> record(time_input span, record_options options = {},
                                          std::optional<ode::endpoint_policy> endpoint = {})
    {
        return record(system().time_value(span), std::move(options), endpoint);
    }

    /// Capture a duration from the current epoch using the requested sampling policy.
    [[nodiscard]] trajectory<real> record(time_input span, recorder<real> &capture,
                                          std::optional<ode::endpoint_policy> endpoint = {})
    {
        return record(system().time_value(span), capture, endpoint);
    }

    /// Continue recording into caller-provided storage with the existing cadence.
    void record(time_input span, recorder<real> &capture, recording_storage<real> auto &storage,
                std::optional<ode::endpoint_policy> endpoint = {})
    {
        record(system().time_value(span), capture, storage, endpoint);
    }

    /** Returning a trajectory starts a new recording at the current simulation time. */
    [[nodiscard]] trajectory<real> record(real duration, recorder<real> &recorder,
                                          std::optional<ode::endpoint_policy> endpoint = {});
    /// Stream the requested number of accepted steps into the supplied storage.
    [[nodiscard]] trajectory<real> record_steps(std::size_t steps, recorder<real> &recorder);

    /** Supplying storage continues the recorder's cadence across calls. */
    void record(real duration, recorder<real> &recorder, recording_storage<real> auto &storage,
                std::optional<ode::endpoint_policy> endpoint = {});
    /// Stream the requested number of accepted steps into the supplied storage.
    void record_steps(std::size_t steps, recorder<real> &recorder, recording_storage<real> auto &storage);

    /** Restore the starting time, initial timestep and particles, and clear counters. */
    void reset();

    using physical_view = physical_simulation<simulation>;

    /// Borrow the simulation with physical scales, rejecting systems without references.
    [[nodiscard]] physical_view physical() const &
    {
        if (!has_physical_units())
        {
            throw std::invalid_argument("Physical access requires reference scales");
        }
        return physical_view{*this};
    }
    /// Prevent a borrowed view from outliving its temporary owner.
    physical_view physical() const && = delete;

    /// Borrow a physical view when reference scales are available.
    [[nodiscard]] std::optional<physical_view> try_physical() const &
    {
        if (!has_physical_units())
        {
            return std::nullopt;
        }
        return physical();
    }
    /// Prevent a borrowed view from outliving its temporary owner.
    auto try_physical() const && = delete;

    /// Borrow physical measurements of the current simulation state.
    [[nodiscard]] auto analysis() const &
    {
        return astro::analysis::analysis_view<simulation>{*this};
    }
    /// Prevent a borrowed view from outliving its temporary owner.
    auto analysis() const && = delete;

    /// Return the unit system associated with these numerical coordinates.
    [[nodiscard]] unit_system units() const
    {
        return system().units();
    }
    /// Check whether the simulation can restore dimensional measurements.
    [[nodiscard]] bool has_physical_units() const
    {
        return units().has_physical_scale();
    }
    /// Return the solver's current proposed step in simulation time units.
    [[nodiscard]] real timestep() const
    {
        return solver_.get_dt();
    }
    /// Return the gravitational softening length in system coordinates.
    [[nodiscard]] real softening() const
    {
        const auto &[gravity, length, method, opening] = system().config();
        return length;
    }
    /// Return the position of the specified particle in the active frame.
    [[nodiscard]] vec3<real> position(particle::particle_id id) const
    {
        const auto &[positions, velocities] = state();
        return positions.at(system().particles().slot_for(id));
    }
    /// Return the velocity of the specified particle in the active frame.
    [[nodiscard]] vec3<real> velocity(particle::particle_id id) const
    {
        const auto &[positions, velocities] = state();
        return velocities.at(system().particles().slot_for(id));
    }
    /// Look up the particle mass by stable identifier.
    [[nodiscard]] real mass(particle::particle_id id) const
    {
        const auto &bodies = system().particles();
        return bodies.masses()[bodies.slot_for(id)];
    }
    /// Look up the particle radius by stable identifier.
    [[nodiscard]] real radius(particle::particle_id id) const
    {
        const auto &bodies = system().particles();
        return bodies.radii()[bodies.slot_for(id)];
    }
    /// Compute the gravitational parameter G m for one particle.
    [[nodiscard]] auto mu(particle::particle_id id) const
    {
        const auto &[gravity, length, method, opening] = system().config();
        return math::grav::gravitational_parameter(static_cast<units::output_real<real>>(mass(id)), gravity);
    }

    /** Borrow the live solution. Copy it to retain a snapshot across steps. */
    [[nodiscard]] const ode::state<real> &state() const noexcept
    {
        return solver_.get_sol();
    }
    /// Return the current epoch in simulation time units.
    [[nodiscard]] real time() const noexcept
    {
        return solver_.get_t();
    }
    /// Borrow the immutable system shared by independent simulations.
    [[nodiscard]] const nbody::system<real> &system() const noexcept
    {
        const auto &[source, tree] = forces_;
        return *source;
    }
    /// Inspect the active integrator and its cumulative counters.
    [[nodiscard]] const Solver &solver() const noexcept
    {
        return solver_;
    }

  private:
    template <class, class> friend class detail::reported_run;
    /// Publish recording events only when a reporter was supplied.
    trajectory<real> run_impl(time_input span, run_options options, auto &&reporter);

    /**
     * Advance by a duration and call accepted() after every committed step.
     *
     * Runs, recordings and profiles share this call. Only fixed solvers take an endpoint
     * policy, so the policy is forwarded to them and ignored for adaptive solvers, where
     * detail::resolve_endpoint() has already required the exact target.
     */
    void solve_observed(real duration, auto &accepted, ode::endpoint_policy endpoint);

    /** Each simulation reuses its own tree, including during rejected trial steps. */
    struct force_evaluator
    {
        std::shared_ptr<const nbody::system<real>> system;
        mutable barnes_hut<real> tree{};

        /// Borrow particle properties in force evaluation order.
        const auto &particles() const
        {
            return system->particles();
        }
        /// Borrow the immutable gravity parameters used by the solver callback.
        const auto &config() const
        {
            return system->config();
        }

        /// Evaluate the derivative using this simulation's reusable gravity workspace.
        void operator()(real t, const ode::state<real> &state, ode::derivative<real> &out) const
        {
            (*system)(t, state, out, tree);
        }
    } forces_;

    /// Reject a null system before accessing its time scale.
    static unit_system checked_units(const std::shared_ptr<const nbody::system<real>> &source)
    {
        if (!source) throw std::invalid_argument("Simulation requires a system");
        return source->units();
    }

    Solver solver_;
    real initial_time_;
    real initial_dt_;
    detail::run_identity run_id_;

    /// Reset the sampler and allocate an owning trajectory for the selected particles.
    trajectory<real> start_recording(recorder<real> &recorder) const;
    /// Run one recording segment and publish partial metadata if integration fails.
    void record_run(recorder<real> &recorder, recording_storage<real> auto &storage, auto &&run);
};

/** Cartesian state at a known epoch. Solver history is deliberately independent. */
template <math::floating_point R> struct initial_conditions
{
    particle::particle_batch<R> particles;
    time_input epoch{0};
    system_options<R> gravity{};
};

/** Bind a configured integrator to an existing immutable system. */
template <math::floating_point R, class Solver>
auto make_sim(std::shared_ptr<const system<R>> source, method<Solver> spec, time_input initial_time = 0)
{
    if (!source) throw std::invalid_argument("Simulation requires a system");
    return simulation<R, Solver>(source, spec, source->time_value(initial_time));
}

/** Validate time inputs before consuming the particle storage. */
template <math::floating_point R, class Solver>
auto make_sim(particle::particle_batch<R> &&bodies, method<Solver> spec,
              std::type_identity_t<simulation_options<R>> options = {})
{
    const auto &[initial_time, settings] = options;
    const auto scales = bodies.resolved_units();
    const auto epoch = astro::resolve<R>(initial_time, scales);
    if (!numeric::finite(epoch)) throw std::invalid_argument("Initial time must be finite");
    auto solver = spec.template bind<R>(scales);
    return simulation(make_system(bodies, settings), std::move(solver), epoch);
}

/// Preserve a named batch for other simulations.
template <math::floating_point R, class Solver>
auto make_sim(const particle::particle_batch<R> &bodies, method<Solver> spec,
              std::type_identity_t<simulation_options<R>> options = {})
{
    return make_sim(particle::particle_batch<R>{bodies}, spec, options);
}

/// Start a fresh solver at the saved epoch using the saved gravity configuration.
template <math::floating_point R, class Solver>
auto make_sim(initial_conditions<R> initial, method<Solver> spec)
{
    auto &[bodies, epoch, gravity] = initial;
    return make_sim(std::move(bodies), spec, {epoch, gravity});
}

/// Retain template shorthand for fixed and adaptive methods with default settings.
template <class Solver, class Source>
auto make_sim(Source &&source, time_input dt)
{
    return make_sim(std::forward<Source>(source), method<solver_for<Solver>>(dt));
}

/// Specify the initial epoch when integrating an existing system.
template <class Solver, math::floating_point R>
auto make_sim(std::shared_ptr<const system<R>> source, time_input dt, time_input epoch)
{
    return make_sim(std::move(source), method<solver_for<Solver>>(dt), epoch);
}

/// Apply particle-system options with the template shorthand.
template <class Solver, math::floating_point R>
auto make_sim(const particle::particle_batch<R> &bodies, time_input dt,
              std::type_identity_t<simulation_options<R>> options)
{
    return make_sim(bodies, method<solver_for<Solver>>(dt), options);
}

/// Move temporary particle batches into the simulation.
template <class Solver, math::floating_point R>
auto make_sim(particle::particle_batch<R> &&bodies, time_input dt,
              std::type_identity_t<simulation_options<R>> options)
{
    return make_sim(std::move(bodies), method<solver_for<Solver>>(dt), options);
}
} // namespace astro::nbody

#include "simulation.tpp"
