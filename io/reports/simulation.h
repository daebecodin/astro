/** @file
 * Describe a system before integration and report actual recording statistics afterward.
 */
#pragma once

#include "../format.h"
#include "core/simulation/simulation.h"
#include "io/namespaces.h"
#include "math/throw_if.h"

namespace io
{
namespace detail
{
/** Resolve a presentation scale without changing solver time or stored epochs. */
struct clock_units
{
    long double factor = 1;
    std::string symbol;
};

inline clock_units display_clock(const auto &run, std::optional<units::time> requested = {})
{
    const auto &[settings, start, end, counts, frames, interrupted] = run;
    const auto &[gravity, labels, refs, size, bodies] = settings->source();
    const auto &[length, mass, time] = labels;
    if (!requested)
    {
        return {1, time};
    }
    astro::throw_if(!refs, "A physical clock requires recorded reference scales");
    const auto &[l, m, source, mode] = refs->system();
    const auto &[seconds, symbol] = *requested;
    return {units::conversion_factor(source, *requested), std::string(symbol)};
}

/**
 * Round n = (target - start) / dt to the whole number of steps that an endpoint policy takes.
 *
 *   exact, fixed_step_after   ceil(n)
 *   fixed_step_before         floor(n)
 *   fixed_step_nearest        round(n), keeping the earlier step on a tie
 */
template <class R> R round_steps(R steps, ode::endpoint endpoint)
{
    using enum ode::endpoint;
    switch (endpoint)
    {
    case exact:
    case fixed_step_after:
        return std::ceil(steps);
    case fixed_step_before:
        return std::floor(steps);
    case fixed_step_nearest:
        break;
    }
    /* Match the solver, which keeps the earlier time on a tie. */
    const R before = std::floor(steps);
    return steps - before > R{0.5} ? before + 1 : before;
}

/**
 * Predict how many fixed steps a run takes. See round_steps() for the endpoint policies.
 *
 * Division can turn 300 steps into 300.0000001, so a whole number of steps is accepted first
 * using the solver's own roundoff rule. The check needs at least one step because an oversized
 * dt would otherwise report zero.
 *
 * This remains an estimate. Roundoff accumulated over a long run can change the result by one
 * for the full-step policies.
 */
template <class R> R estimated_steps(R start, R target, R dt, ode::endpoint endpoint)
{
    const R steps = (target - start) / dt;
    const R whole = std::round(steps);
    if (whole > 0 && ode::detail::solve_done(start + whole * dt, dt, target))
    {
        return whole;
    }
    return round_steps(steps, endpoint);
}

/** Predict the saved frames of an evenly sampled run that keeps its first and last state. */
template <class R> R estimated_frames(R start, R target, R interval)
{
    return 1 + std::ceil((target - start) / interval);
}

/// Print the time range and first step, then the tolerances or the expected number of steps.
inline void solver_settings(const format &fmt, const auto &run, auto target, const clock_units &clock,
                            std::optional<ode::endpoint> endpoint)
{
    const auto &[name, method, dt, adaptive] = run.settings->solver();
    const auto &[factor, time] = clock;
    const auto start = run.start_time;
    auto &out = fmt.stream();
    std::println(out, "Initial time        {} {}\nTarget time         {} {}\n{:<20}{} {}", fmt.number(start * factor),
                 time, fmt.number(target * factor), time, adaptive ? "Initial step" : "Time step",
                 fmt.number(dt * factor), time);
    if (adaptive)
    {
        const auto &[atol, rtol, minimum, maximum, retries, controller] = *adaptive;
        std::println(out, "Relative tolerance  {}\nAbsolute tolerance  {}", fmt.number(rtol), fmt.number(atol));
        return;
    }
    const auto policy = endpoint.value_or(ode::endpoint::exact);
    std::println(out, "Estimated steps     {:.0f}", estimated_steps(start, target, dt, policy));
}

/// Print how often frames are saved and whether they hold velocities.
inline void sampling_settings(const format &fmt, const auto &run, auto target, const clock_units &clock)
{
    const auto &[every, interval, times] = run.settings->cadence();
    const auto &[velocities, initial, final] = run.settings->contents();
    const auto &[factor, time] = clock;
    auto &out = fmt.stream();
    if (interval)
    {
        std::println(out, "Output interval     {} {}", fmt.number(*interval * factor), time);
        if (initial && final)
        {
            std::println(out, "Estimated frames    {:.0f}", estimated_frames(run.start_time, target, *interval));
        }
    }
    else if (!times.empty())
    {
        std::println(out, "Scheduled epochs    {}", times.size());
    }
    else
    {
        std::println(out, "Save every          {} accepted steps", every);
    }
    std::println(out, "Save velocities     {}", velocities);
}

/// Describe a run before it starts. G is in simulation units and times use the selected clock.
inline void settings(const format &fmt, const auto &run, auto target, const clock_units &clock,
                     std::optional<ode::endpoint> endpoint = {})
{
    const auto &[gravity, units, refs, count, bodies] = run.settings->source();
    const auto &[G, epsilon, solver, opening] = gravity;
    auto &out = fmt.stream();
    heading(out, "Simulation info");
    std::println(out, "Integrator          {}\nParticles           {}\nGravity             {}\nG                   {}",
                 run.settings->method, count, solver == nbody::gravity_solver::direct ? "Direct" : "Barnes-Hut",
                 fmt.number(G));
    solver_settings(fmt, run, target, clock, endpoint);
    sampling_settings(fmt, run, target, clock);
}

/// Report actual endpoints, including fixed-step rounding and interrupted runs.
inline void summary(const format &fmt, const auto &run, const clock_units &clock)
{
    const auto &[config, start, end, counts, frames, interrupted] = run;
    const auto &[accepted, rejected, evaluations] = counts;
    const auto &[factor, time] = clock;
    auto &out = fmt.stream();
    heading(out, interrupted ? "Simulation interrupted" : "Simulation complete");
    std::println(out,
                 "Final time          {} {}\nAccepted steps      {}\nRejected steps      {}\nForce evaluations   "
                 "{}\nRecorded frames     {}",
                 fmt.number(end * factor), time, accepted, rejected, evaluations, frames);
}
} // namespace detail

/// Inspect a live simulation without advancing its solver.
template <class R, class Solver> void print(const nbody::simulation<R, Solver> &sim, format fmt = {})
{
    auto &out = fmt.stream();
    detail::heading(out, "Simulation");
    std::println(out, "Integrator          {}\nParticles           {}\nCurrent time        {}\nTime step           {}",
                 sim.solver().get_method(), sim.system().particles().size(), fmt.number(sim.time()),
                 fmt.number(sim.timestep()));
}
} // namespace io
