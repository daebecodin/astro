/** @file
 * Implement simulation construction, reset, accepted-step capture and run reporting.
 */
#pragma once

#include "core/cleanup.h"
#include "simulation.h"
#include "math/throw_if.h"

#include <utility>

namespace astro::nbody
{
/// Keep ordinary runs free of output and wall-clock measurements.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::run(time_input span, run_options options)
{
    return run_impl(span, std::move(options), nullptr);
}

/// Own a recorder for the duration of one step-based run.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::run_steps(std::size_t steps, run_options options)
{
    recorder<real> capture(std::move(options));
    return record_steps(steps, capture);
}

/// Observe first, so that measured times leave out the copy of the state.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::profile(real duration, run_options options, auto &&observe)
{
    recorder<real> capture(std::move(options));
    auto history = start_recording(capture);
    record_run(capture, history, [&](auto &accepted) {
        auto sample = [&] {
            observe();
            accepted();
        };
        solve_observed(duration, sample, ode::endpoint::exact);
    });
    return history;
}

/// Begin after recording settings resolve. Preserve the original exception on interruption.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::run_impl(time_input span, run_options options, auto &&reporter)
{
    const auto duration = system().time_value(span);
    constexpr bool reporting = !std::same_as<std::remove_cvref_t<decltype(reporter)>, std::nullptr_t>;
    const auto target = ode::detail::target_time(time(), duration);
    /* The recorder rejects an endpoint, so take it out of the options first. */
    const auto requested = std::exchange(options.endpoint, {}).value_or(ode::endpoint::exact);
    const auto endpoint = detail::resolve_endpoint<real, Solver>(requested);
    recorder<real> capture(std::move(options));
    auto history = start_recording(capture);
    const auto record_frames = [&] {
        record_run(capture, history, [&](auto &accepted) {
            if constexpr (reporting)
            {
                /* The policy argument is optional for observers. Older ones take only the run and its target. */
                const auto &info = *capture.metadata();
                if constexpr (requires { reporter.begin(info, target, endpoint); })
                {
                    reporter.begin(info, target, endpoint);
                }
                else
                {
                    reporter.begin(info, target);
                }
            }
            auto sample = [&] {
                accepted();
                if constexpr (reporting)
                {
                    reporter.update(time());
                }
            };
            solve_observed(duration, sample, endpoint);
        });
    };
    /* The observer still learns that an interrupted run ended. */
    const auto report_interruption = [&] {
        if constexpr (reporting)
        {
            if (history.metadata())
            {
                reporter.end(*history.metadata());
            }
        }
    };
    astro::detail::cleanup_on_failure(record_frames, report_interruption);
    if constexpr (reporting)
    {
        reporter.end(*history.metadata());
    }
    return history;
}

/** Select the solver overload at compile time. Adaptive solvers have no policy argument. */
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
void simulation<real, Solver>::solve_observed(real duration, auto &accepted, ode::endpoint endpoint)
{
    if constexpr (detail::fixed_solver<real, Solver>)
    {
        solver_.solve(forces_, duration, accepted, endpoint);
    }
    else
    {
        solver_.solve(forces_, duration, accepted);
    }
}

/// Bind the initial system state to an independent solver at the supplied epoch.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
simulation<real, Solver>::simulation(std::shared_ptr<const nbody::system<real>> system, Solver solver,
                                     std::type_identity_t<real> t0)
    : forces_{std::move(system)}, solver_(std::move(solver)), initial_time_(t0), initial_dt_(solver_.get_dt())
{
    const auto &[source, tree] = forces_;
    throw_if(!source, "Simulation requires a system");
    solver_.initialize(initial_time_, this->system().initial_state());
}

/// Restore the initial epoch, step, state and independent recording identity.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
void simulation<real, Solver>::reset()
{
    solver_.reset(initial_time_, this->system().initial_state());
    solver_.set_dt(initial_dt_);
    run_id_ = detail::run_identity{};
}

/// Reset the sampler and allocate an owning trajectory for the selected particles.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::start_recording(recorder<real> &recorder) const
{
    recorder.reset();
    const auto &[save, selection, velocities, initial, final, units, diagnostics, endpoint] = recorder.options();
    const auto ids = selection.empty() ? system().particles().ids() : recorder.ids();
    return trajectory<real>(ids, velocities);
}

/// Capture a duration from the current epoch using the requested sampling policy.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::record(time_input span, recorder<real> &recorder,
                                                 std::optional<ode::endpoint> endpoint)
{
    const auto duration = system().time_value(span);
    ode::detail::target_time(time(), duration);
    const auto policy = detail::resolve_endpoint<real, Solver>(endpoint);
    auto history = start_recording(recorder);
    record(duration, recorder, history, policy);
    return history;
}

/// Capture a fixed number of accepted steps using the recorder cadence.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
trajectory<real> simulation<real, Solver>::record_steps(std::size_t steps, recorder<real> &recorder)
{
    auto history = start_recording(recorder);
    record_steps(steps, recorder, history);
    return history;
}

/// Continue recording into caller-provided storage with the existing cadence.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
void simulation<real, Solver>::record(time_input span, recorder<real> &recorder, recording_storage<real> auto &storage,
                                      std::optional<ode::endpoint> endpoint)
{
    const auto duration = system().time_value(span);
    ode::detail::target_time(time(), duration);
    const auto policy = detail::resolve_endpoint<real, Solver>(endpoint);
    record_run(recorder, storage, [&](auto &accepted) { solve_observed(duration, accepted, policy); });
}

/// Stream the requested number of accepted steps into the supplied storage.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
void simulation<real, Solver>::record_steps(std::size_t steps, recorder<real> &recorder,
                                            recording_storage<real> auto &storage)
{
    record_run(recorder, storage, [&](auto &accepted) { solver_.solve_steps(forces_, steps, accepted); });
}

/// Run one recording segment and publish partial metadata if integration fails.
template <math::floating_point real, typename Solver>
    requires std::derived_from<Solver, ode::ode_base<Solver, real>>
void simulation<real, Solver>::record_run(recorder<real> &recorder, recording_storage<real> auto &storage, auto &&run)
{
    const auto &[source, tree] = forces_;
    const auto &[identity] = run_id_;
    recorder.begin_run(source, solver_, identity);
    recorder.initial(time(), state(), storage);
    auto accepted = [&] { recorder.sample(solver_, storage); };
    const auto record_frames = [&] {
        run(accepted);
        recorder.final(time(), state(), storage);
    };
    /* Keep accepted samples, without publishing a failed step as a final frame. */
    astro::detail::cleanup_on_failure(record_frames, [&] { recorder.end_run(solver_, storage, true); });
    recorder.end_run(solver_, storage);
}
} // namespace astro::nbody
