/** @file
 * Display common Astro figures through the standalone plotting window.
 */
#pragma once

#include "measurements.h"
#include "plot/render.h"

namespace plots
{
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
        measurements data(history);
        const group components("Energy", {data.kinetic_energy(), data.potential_energy(),
                                           data.total_energy()});
        show(figure::xy().line(data.time(), components));
    }

    /// Display the three components of recorded linear momentum.
    template<class R>
    void momentum(const astro::nbody::trajectory<R>& history)
    {
        measurements data(history);
        show(figure::xy().line(data.time(), data.linear_momentum()));
    }
}
