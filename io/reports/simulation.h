/** @file
 * Describe a system before integration and report actual recording statistics afterward.
 */
#pragma once

#include "../format.h"
#include "core/simulation/recording/estimates.h"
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
    if (!requested)
    {
        return {1, run.settings->units.time};
    }
    astro::throw_if(!run.settings->references, "A physical clock requires recorded reference scales");
    return {units::conversion_factor(run.settings->references->system().time, *requested),
            std::string(requested->symbol)};
}

/// Print the time range and first step, then the tolerances or the expected number of steps.
inline void solver_settings(const format &fmt, const auto &run, auto target, const clock_units &clock,
                            std::optional<ode::endpoint> endpoint)
{
    const auto &settings = *run.settings;
    const auto &[factor, time] = clock;
    const auto start = run.start_time;
    auto &out = fmt.stream();
    std::println(out, "Initial time        {} {}\nTarget time         {} {}\n{:<20}{} {}", fmt.number(start * factor),
                 time, fmt.number(target * factor), time, settings.adaptive ? "Initial step" : "Time step",
                 fmt.number(settings.initial_dt * factor), time);
    if (const auto &adaptive = settings.adaptive)
    {
        std::println(out, "Relative tolerance  {}\nAbsolute tolerance  {}", fmt.number(adaptive->rtol),
                     fmt.number(adaptive->atol));
        return;
    }
    const auto policy = endpoint.value_or(ode::endpoint::exact);
    std::println(out, "Estimated steps     {:.0f}",
                 nbody::detail::estimated_steps(start, target, settings.initial_dt, policy));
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
            std::println(out, "Estimated frames    {:.0f}",
                         nbody::detail::estimated_frames(run.start_time, target, *interval));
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
    const auto &settings = *run.settings;
    const bool direct = settings.gravity.gravity == nbody::gravity_solver::direct;
    auto &out = fmt.stream();
    heading(out, "Simulation info");
    std::println(out, "Integrator          {}\nParticles           {}\nGravity             {}\nG                   {}",
                 settings.method, settings.system_size, direct ? "Direct" : "Barnes-Hut",
                 fmt.number(settings.gravity.G));
    solver_settings(fmt, run, target, clock, endpoint);
    sampling_settings(fmt, run, target, clock);
}

/// Report actual endpoints, including fixed-step rounding and interrupted runs.
inline void summary(const format &fmt, const auto &run, const clock_units &clock)
{
    const auto &[accepted, rejected, evaluations] = run.counts;
    const auto &[factor, time] = clock;
    auto &out = fmt.stream();
    heading(out, run.interrupted ? "Simulation interrupted" : "Simulation complete");
    std::println(out,
                 "Final time          {} {}\nAccepted steps      {}\nRejected steps      {}\nForce evaluations   "
                 "{}\nRecorded frames     {}",
                 fmt.number(run.end_time * factor), time, accepted, rejected, evaluations, run.samples);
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
