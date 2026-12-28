/** @file
 * Expand method sweeps and separate monotonic solve timing from state capture.
 */
#pragma once

#include "core/cleanup.h"
#include "core/simulation/run.h"
#include "math/throw_if.h"

#include <ranges>

namespace astro
{
namespace detail
{
/** Monotonic, so a change of the system time cannot distort a measurement. */
using bench_clock = std::chrono::steady_clock;

/** Set the requested tolerances, or keep the solver's defaults. Fixed solvers reject any request. */
void apply_tolerance(auto &solver, const std::optional<tolerance> &requested)
{
    if (!requested)
    {
        return;
    }
    if constexpr (requires { solver.get_atol(); })
    {
        const auto &[relative, absolute] = *requested;
        solver.set_tolerances(absolute.value_or(solver.get_atol()), relative);
    }
    else
    {
        throw std::invalid_argument("Fixed integrators do not accept tolerances");
    }
}

/**
 * Return the seconds that one solve takes.
 *
 * Only the solve belongs between the two clock readings. Create the simulation before this call
 * and check the result after it.
 */
template <math::floating_point R, class Solver> double timed_solve(nbody::simulation<R, Solver> &sim, R duration)
{
    const auto start = bench_clock::now();
    if constexpr (nbody::detail::fixed_solver<R, Solver>)
    {
        sim.solve(duration, ode::endpoint::exact);
    }
    else
    {
        sim.solve(duration);
    }
    const std::chrono::duration<double> elapsed = bench_clock::now() - start;
    return elapsed.count();
}

/** Require a run that reached its end time with finite values. */
template <math::floating_point R, class Solver>
void check_finished(const nbody::simulation<R, Solver> &sim, R duration, const char *message)
{
    throw_if<std::runtime_error>(!ode::detail::solve_done(sim.time(), sim.solver().get_last_dt(), duration), message);
    ode::check_sol_integrity(sim.state());
}

/** Record how much wall time had passed when each saved frame was accepted. */
class frame_clock
{
    std::vector<double> &wall_;
    std::size_t every_;
    double last_{};
    bench_clock::time_point start_;

  public:
    /** Start the clock. The first entry belongs to the initial state. */
    frame_clock(std::vector<double> &wall, std::size_t every) : wall_(wall), every_(every)
    {
        wall_.push_back(0);
        start_ = bench_clock::now();
    }

    /** Read the clock after an accepted step, before its state is copied. */
    void accepted(std::size_t step)
    {
        last_ = std::chrono::duration<double>(bench_clock::now() - start_).count();
        if (step % every_ == 0)
        {
            wall_.push_back(last_);
        }
    }

    /** Add the final state if it was saved between two regular frames. */
    void finish(std::size_t frames)
    {
        if (wall_.size() < frames)
        {
            wall_.push_back(last_);
        }
    }
};

/** Sample a run at evenly spaced times, so that different solvers can be compared. */
template <math::floating_point R> class grid_sampler
{
    nbody::recorder<R> recorder_;
    nbody::trajectory<R> &grid_;

  public:
    /** Save the initial state. `grid` must outlive this sampler. */
    grid_sampler(time_input interval, nbody::trajectory<R> &grid,
                 const std::shared_ptr<const nbody::system<R>> &initial, const auto &sim)
        : recorder_(nbody::run_options{.save = nbody::every(interval)}), grid_(grid)
    {
        recorder_.begin_run(initial, sim.solver());
        recorder_.initial(sim.time(), sim.state(), grid_);
    }

    /** Save every grid time that the latest accepted step passed. */
    void accepted(const auto &solver)
    {
        recorder_.sample(solver, grid_);
    }

    /** Save the final state and the run's metadata. */
    void finish(const auto &sim)
    {
        recorder_.final(sim.time(), sim.state(), grid_);
        recorder_.end_run(sim.solver(), grid_);
    }
};
} // namespace detail

/// Retain the immutable source and validate trial counts and sampling intervals.
template <math::floating_point R>
bench<R>::bench(source initial, bench_options options) : system_(std::move(initial)), options_(options)
{
    const auto &[trials, warmup, every, interval, diagnostics] = options;
    throw_if(!system_ || !trials || !every || warmup >= SIZE_MAX - trials,
             "Expected system, positive trials and sampling cadence");
    if (interval)
    {
        ode::check_timestep(system_->time_value(*interval));
    }
}

/// Expand the fixed-size sweep into independent solver settings.
template <math::floating_point R>
template <std::size_t I, std::size_t S, std::size_t T>
bench<R>::bench(source initial, const astro::methods<I, S, T> &methods, bench_options options)
    : bench(std::move(initial), options)
{
    const auto &[ids, sizes, errors] = methods;
    const auto &[solvers] = ids;
    const auto &[times] = sizes;
    const auto &[settings] = errors;
    for (auto id : solvers)
    {
        for (auto dt : times)
        {
            register_method(id, system_->time_value(dt), settings);
        }
    }
}

/// Register one row per tolerance, or a single row with the solver's defaults.
template <math::floating_point R>
template <class Solver>
void bench<R>::add_each(R step, std::span<const tolerance> errors)
{
    if (errors.empty())
    {
        add<Solver>(step, {});
    }
    for (auto error : errors)
    {
        add<Solver>(step, error);
    }
}

/// Dispatch a solver identifier. Fixed methods ignore the tolerances of a mixed sweep.
template <math::floating_point R>
void bench<R>::register_method(integrator id, R step, std::span<const tolerance> errors)
{
    using F = ode::fixed<R>;
    using A = ode::adaptive<R>;
    using enum integrator;
    switch (id)
    {
    case euler:
        return add<typename F::euler>(step, {});
    case euler_cromer:
        return add<typename F::euler_cromer>(step, {});
    case leapfrog:
        return add<typename F::leapfrog>(step, {});
    case rk4:
        return add<typename F::rk4>(step, {});
    case adams_bashforth:
        return add<typename F::adams_bashforth>(step, {});
    case whfast:
        return add<typename F::whfast>(step, {});
    case rkf45:
        return add_each<typename A::rkf45>(step, errors);
    case dopri54:
        return add_each<typename A::dopri54>(step, errors);
    case rkf78:
        return add_each<typename A::rkf78>(step, errors);
    case vern65:
        return add_each<typename A::vern65>(step, errors);
    case gr15:
        return add_each<typename A::gr15>(step, errors);
    }
    throw std::invalid_argument("Unknown integrator");
}

/// Select a numerical comparison solution sampled on the same physical grid.
template <math::floating_point R>
template <class Solver>
bench<R> &bench<R>::reference(time_input step, std::optional<tolerance> error)
{
    const auto &[count, warmup, every, interval, diagnostics] = options_;
    throw_if(!interval, "Reference comparison needs a common save_interval");
    add<Solver>(system_->time_value(step), error);
    reference_ = std::move(jobs_.back());
    jobs_.pop_back();
    return *this;
}

/// Register one row for every combination of step and tolerance.
template <math::floating_point R>
template <class Solver, std::size_t S, std::size_t T>
bench<R> &bench<R>::against(const steps<S> &sizes, const tolerances<T> &errors)
{
    const auto &[times] = sizes;
    const auto &[settings] = errors;
    for (auto dt : times)
    {
        add_each<Solver>(system_->time_value(dt), settings);
    }
    return *this;
}

/** Dispatch once per trial. No erased callback runs inside the force loop. */
template <math::floating_point R>
template <class Solver>
void bench<R>::add(R step, std::optional<tolerance> error)
{
    nbody::solver_for<Solver> prototype(step);
    detail::apply_tolerance(prototype, error);
    result entry{prototype.get_method(), step, error};
    jobs_.emplace_back(std::move(entry),
                       [initial = system_, options = options_, prototype](result &row, R duration, bool trace) {
                           nbody::simulation sim(initial, prototype);
                           if (trace)
                           {
                               return profile(row, sim, initial, duration, options);
                           }
                           const double seconds = detail::timed_solve(sim, duration);
                           detail::check_finished(sim, duration, "Incomplete timed solve");
                           row.add_trial(seconds);
                       });
}

/** Wall times are read before a state is copied. Interpolated samples have no wall time. */
template <math::floating_point R>
template <class Solver>
void bench<R>::profile(result &row, nbody::simulation<R, Solver> &sim, const source &initial, R duration,
                       const bench_options &options)
{
    constexpr auto incomplete = "Incomplete benchmark trace";
    auto [path, grid, wall] = row.recordings();
    const auto &[count, warmup, every, interval, diagnostics] = options;
    const nbody::run_options recording{.save = nbody::every_steps(every),
                                       .diagnostics = {.save_every = diagnostics ? every : 0}};
    std::optional<detail::grid_sampler<R>> sampler;
    if (interval)
    {
        grid.emplace(initial->particles().ids(), true);
        sampler.emplace(*interval, *grid, initial, sim);
    }

    const auto &solver = sim.solver();
    detail::frame_clock clock(wall, every);
    path = nbody::detail::profiled_run(sim).run(duration, recording, [&] {
        clock.accepted(solver.get_nstep());
        if (sampler)
        {
            sampler->accepted(solver);
        }
    });
    clock.finish(path->frame_count());

    throw_if<std::runtime_error>(wall.size() != path->frame_count(), incomplete);
    detail::check_finished(sim, duration, incomplete);
    if (sampler)
    {
        sampler->finish(sim);
    }
    row.summarize();
}

/// Profile the reference solver, if one was selected. An error here ends the benchmark.
template <math::floating_point R> auto bench<R>::run_reference(R duration) const -> std::shared_ptr<const result>
{
    if (!reference_)
    {
        return nullptr;
    }
    const auto &[entry, execute] = *reference_;
    const auto baseline = std::make_shared<result>(entry);
    execute(*baseline, duration, true);
    return baseline;
}

/// Run one method once and keep only what this round is meant to measure.
template <math::floating_point R>
void bench<R>::run_once(const task &execute, result &row, R duration, round_type round,
                        const std::shared_ptr<const result> &baseline)
{
    const bool profiled = round == round_type::profile;
    execute(row, duration, profiled);
    if (round == round_type::warmup)
    {
        row.trials.clear();
    }
    if (profiled && baseline)
    {
        row.compare(baseline);
    }
}

/// Warmups come first, then the timed trials, then one profile.
template <math::floating_point R> auto bench<R>::round_at(std::size_t index) const -> round_type
{
    const auto &[trials, warmup, every, interval, diagnostics] = options_;
    if (index < warmup)
    {
        return round_type::warmup;
    }
    return index < warmup + trials ? round_type::timed : round_type::profile;
}

/// Interleave warmups and trials before recording one separate profile per setting.
template <math::floating_point R>
auto bench<R>::run(time_input span) const -> std::vector<result>
{
    const R duration = system_->time_value(span);
    ode::detail::target_time(R{}, duration);
    throw_if(jobs_.empty(), "Register at least one method");

    auto rows = jobs_ | std::views::keys | std::ranges::to<std::vector<result>>();
    const auto baseline = run_reference(duration);
    const auto &[trials, warmup, every, interval, diagnostics] = options_;
    const auto rounds = warmup + trials + 1;
    for (std::size_t index = 0; index < rounds; ++index)
    {
        /* Start each round with a different method, so none always runs first. */
        for (std::size_t j = 0; j < rows.size(); ++j)
        {
            const auto i = (index + j) % rows.size();
            const auto &[entry, execute] = jobs_[i];
            auto &row = rows[i];
            /* A failed method keeps its message and is skipped from then on. The others still run. */
            if (row.failure.empty())
            {
                const auto error = detail::capture_failure(
                    [&] { run_once(execute, row, duration, round_at(index), baseline); });
                row.failure = error.value_or("");
            }
        }
    }
    return rows;
}
} // namespace astro
