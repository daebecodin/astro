/** @file
 * Display common Astro figures through the standalone plotting window.
 */
#pragma once

#include "measurements.h"
#include "plot/render.h"

#include <utility>

namespace plots
{
    namespace detail
    {
        /// Plot a group of measured components against their shared recording times.
        inline void show_components(const std::pair<series, group>& samples)
        {
            const auto& [time, components] = samples;
            show(figure::xy().line(time, components));
        }
    }

    /// Display a recorded XY projection without advancing a solver.
    inline void system(const trajectory::detail::recording auto& history)
    {
        show(trajectory::xy(history));
    }

    /// Advance the simulation once and display its planar trajectory.
    template<class R, class Solver>
    void system(astro::nbody::simulation<R,Solver>& sim, astro::time_input duration)
    {
        plots::system(sim.record(duration));
    }

    /// Display kinetic, potential and total energy from the same recorded trajectory.
    template<class R>
    void energy(const astro::nbody::trajectory<R>& history)
    {
        const measurements data(history);
        detail::show_components({data.time(), group("Energy", {
            data.kinetic_energy(), data.potential_energy(), data.total_energy()})});
    }

    /// Display the three components of recorded linear momentum.
    template<class R>
    void momentum(const astro::nbody::trajectory<R>& history)
    {
        const measurements data(history);
        detail::show_components({data.time(), data.linear_momentum()});
    }
}
