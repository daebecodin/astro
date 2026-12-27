/** @file
 * Describe a system before integration and report actual recording statistics afterward.
 */
#pragma once

#include "../format.h"
#include "core/simulation/simulation.h"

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
    if (!refs)
    {
        throw std::invalid_argument("A physical clock requires recorded reference scales");
    }
    const auto &[l, m, source, mode] = refs->system();
    const auto &[seconds, symbol] = *requested;
    return {units::conversion_factor(source, *requested), std::string(symbol)};
}

/**
 * Predict how many fixed steps a run takes, with n = (target - start) / dt.
 *
 *   exact, fixed_step_after   ceil(n)
 *   fixed_step_before         floor(n)
 *   fixed_step_nearest        round(n), keeping the earlier step on a tie
 *
 * Division can turn 300 steps into 300.0000001, so a whole number of steps is accepted first
 * using the solver's own roundoff rule. The check needs at least one step because an oversized
 * dt would otherwise report zero.
 *
 * This remains an estimate. Roundoff accumulated over a long run can change the result by one
 * for the full-step policies.
 */
template <class R> R estimated_steps(R start, R target, R dt, astro::ode::endpoint_policy endpoint)
{
    using enum astro::ode::endpoint_policy;
    const R steps = (target - start) / dt;
    const R whole = std::round(steps);
    if (whole > 0 && astro::ode::detail::solve_done(start + whole * dt, dt, target))
    {
        return whole;
    }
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

/** Predict the saved frames of an evenly sampled run that keeps its first and last state. */
template <class R> R estimated_frames(R start, R target, R interval)
{
    return 1 + std::ceil((target - start) / interval);
}

/// Print physical values in the recorded simulation units, including normalized reference labels.
inline void settings(const format &fmt, const auto &run, auto target, const clock_units &clock,
                     std::optional<astro::ode::endpoint_policy> endpoint = {})
{
    const auto &[config, start, end, counts, frames, interrupted] = run;
    const auto &[name, method, dt, adaptive] = config->solver();
    const auto &[gravity, units, refs, count, bodies] = config->source();
    const auto &[every, interval, times] = config->cadence();
    const auto &[velocities, initial, final] = config->contents();
    const auto &[G, epsilon, solver, opening] = gravity;
    const auto &[factor, time] = clock;
    auto &out = fmt.stream();
    heading(out, "Simulation info");
    std::println(out, "Integrator          {}\nParticles           {}\nGravity             {}\nG                   {}",
                 method, count, solver == astro::nbody::gravity_solver::direct ? "Direct" : "Barnes-Hut",
                 fmt.number(G));
    std::println(out, "Initial time        {} {}\nTarget time         {} {}\n{:<20}{} {}", fmt.number(start * factor),
                 time, fmt.number(target * factor), time, adaptive ? "Initial step" : "Time step",
                 fmt.number(dt * factor), time);
    if (adaptive)
    {
        const auto &[atol, rtol, minimum, maximum, retries, controller] = *adaptive;
        std::println(out, "Relative tolerance  {}\nAbsolute tolerance  {}", fmt.number(rtol), fmt.number(atol));
    }
    else
    {
        const auto policy = endpoint.value_or(astro::ode::endpoint_policy::fixed_step_nearest);
        std::println(out, "Estimated steps     {:.0f}", estimated_steps(start, target, dt, policy));
    }
    if (interval)
    {
        std::println(out, "Output interval     {} {}", fmt.number(*interval * factor), time);
        if (initial && final)
        {
            std::println(out, "Estimated frames    {:.0f}", estimated_frames(start, target, *interval));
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
template <class R, class Solver> void print(const astro::nbody::simulation<R, Solver> &sim, format fmt = {})
{
    auto &out = fmt.stream();
    detail::heading(out, "Simulation");
    std::println(out, "Integrator          {}\nParticles           {}\nCurrent time        {}\nTime step           {}",
                 sim.solver().get_method(), sim.system().particles().size(), fmt.number(sim.time()),
                 fmt.number(sim.timestep()));
}
} // namespace io
