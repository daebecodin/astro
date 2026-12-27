/** @file
 * Select recorded quantities and write an optional summary after integration.
 */
#pragma once

#include "recording/recorder.h"
#include <chrono>
#include <iostream>

namespace astro::nbody
{
    /** A reusable run records velocities by default. Reporting is opt-in. */
    struct run_options
    {
        std::size_t save_every = 1;
        std::optional<sample_time> save_interval{};
        std::vector<sample_time> save_times{};
        std::vector<particle::particle_id> particles{};
        bool velocities = true;
        bool initial = true;
        bool final = true;
        unit_labels units{};
        std::size_t diagnostics_every = 0;
        diagnostic_options diagnostics{};
        bool console = false;
        std::ostream* output = &std::cout;
    };

    namespace detail
    {
        /// Write one run summary including endpoint, sample counts and wall time in seconds.
        template<math::floating_point R>
        void report(std::ostream& out, const run_metadata<R>& run, double wall)
        {
            const auto& [settings, start, end, counts, frames, interrupted] = run;
            const auto& [name, method, dt, adaptive, gravity, units, references, size, particles,
                         cadence, interval, times, velocities, initial, final, diagnostics] = *settings;
            const auto& [G, softening, solver, opening] = gravity;
            const auto& [length, mass, time] = units;
            const auto& [accepted, rejected, evaluations] = counts;
            out << method << " bodies=" << size << " gravity="
                << (solver == gravity_solver::direct ? "direct" : "Barnes-Hut")
                << " units=" << (references ? "physical" : "numerical")
                << " [" << length << ',' << mass << ',' << time << "] start=" << start
                << " end=" << end << " duration=" << end - start << " frames=" << frames
                << " accepted=" << accepted << " rejected=" << rejected
                << " evaluations=" << evaluations << " wall_seconds=" << wall
                << (interrupted ? " interrupted" : " completed") << '\n';
        }
    }
}
