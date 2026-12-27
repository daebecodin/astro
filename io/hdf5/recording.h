/** @file
 * Validate an existing trajectory before reusing it for a simulation request.
 */
#pragma once

#include "hdf5_reader.h"
#include "core/simulation/simulation.h"
#include <algorithm>

namespace io::detail
{
/// Require the same gravity calculation, unit labels and physical reference scales.
template <class R>
void check_recorded_system(const astro::nbody::system<R> &system, const astro::nbody::system_config<R> &gravity,
                           const astro::nbody::unit_labels &labels,
                           const std::optional<astro::nbody::physical_scales> &refs)
{
    const auto &[G, softening, solver, angle] = gravity;
    const auto &[expected_G, expected_softening, expected_solver, expected_angle] = system.config();
    if (G != expected_G || softening != expected_softening || solver != expected_solver || angle != expected_angle)
    {
        throw std::invalid_argument("HDF5 recording uses different gravity settings");
    }

    const auto scales = astro::nbody::detail::recording_scales(system.units());
    if (labels != astro::nbody::detail::recording_units(system.particles().units(), {}) ||
        refs.has_value() != scales.has_value() || (refs && refs->system() != scales->system()))
    {
        throw std::invalid_argument("HDF5 recording uses different units");
    }
}

/// Match the complete first frame, including the order of stable particle IDs.
template <class R, class Solver>
void check_recorded_state(const hdf5_reader<R> &file, const astro::nbody::simulation<R, Solver> &sim,
                          const std::vector<astro::nbody::recorded_particle<R>> &particles)
{
    const auto &bodies = sim.system().particles();
    const auto ids = bodies.ids();
    if (particles.size() != ids.size() || !std::ranges::equal(file.ids(), ids))
    {
        throw std::invalid_argument("HDF5 recording has different particle IDs");
    }
    const auto &[time, positions, velocities] = file.frame(0);
    if (time != sim.time() || !velocities)
    {
        throw std::invalid_argument("HDF5 recording lacks the requested initial state");
    }
    const auto &[initial_positions, initial_velocities] = sim.state();
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        const auto &[id, name, mass, radius] = particles[i];
        if (id != ids[i] || name != bodies.names()[i] || mass != bodies.masses()[i] || radius != bodies.radii()[i] ||
            positions.at(i) != initial_positions.at(i) || velocities->at(i) != initial_velocities.at(i))
        {
            throw std::invalid_argument("HDF5 recording has different initial particle data");
        }
    }
}

/// Reject conflicts before materializing the full trajectory. Always use the same open file for validation and read.
template <class R, class Solver>
auto reuse_recording(const hdf5_reader<R> &file, const astro::nbody::simulation<R, Solver> &sim, R target)
{
    const auto &metadata = file.metadata();
    if (!metadata || !file.frame_count() || !file.has_velocities())
    {
        throw std::invalid_argument("Expected an HDF5 trajectory with metadata and velocities");
    }
    const auto &[settings, start, end, counts, samples, interrupted] = *metadata;
    const auto &[name, method, dt, adaptive, gravity, labels, refs, size, particles, every, interval, schedule,
                 velocities, initial, final, diagnostics] = *settings;
    const auto &solver = sim.solver();
    if (method != solver.get_method() || name != solver.get_name() || dt != solver.get_dt() ||
        adaptive != astro::nbody::detail::make_adaptive_settings<R>(solver))
    {
        throw std::invalid_argument("HDF5 recording uses a different integrator or solver settings");
    }
    const auto &[accepted, rejected, evaluations] = counts;
    if (interrupted || !initial || !final || every != 1 || interval || !schedule.empty() ||
        size != file.particle_count() || samples - 1 != accepted)
    {
        throw std::invalid_argument("Expected a complete HDF5 recording of every accepted step");
    }
    if (start != sim.time() || !astro::ode::detail::solve_done(end, dt, target))
    {
        throw std::invalid_argument("HDF5 recording has a different initial epoch or duration");
    }
    check_recorded_system(sim.system(), gravity, labels, refs);
    check_recorded_state(file, sim, particles);
    auto history = file.read();
    if (history.time(samples - 1) != end)
    {
        throw std::invalid_argument("HDF5 recording is missing its final state");
    }
    return history;
}
} // namespace io::detail
