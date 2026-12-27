/** @file
 * Save and restore one complete simulation state for a restart.
 *
 * A saved state is an ordinary recording with a single frame. It uses the method label
 * "initial_conditions" and zero steps, so every trajectory reader can open it. Loading returns
 * the particles, epoch and gravity options. The integrator and its step history are not stored,
 * so a restart always begins with a fresh solver.
 */
#pragma once

#include "hdf5_reader.h"
#include "hdf5_writer.h"
#include "core/simulation/simulation.h"
#include "io/reports/trajectory.h"
#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

namespace io
{
namespace detail
{
/// Write a single Cartesian state using the trajectory layout with no fictitious solve.
template <class R>
void write_state(const std::filesystem::path &path, const astro::particle::particle_batch<R> &bodies,
                 astro::time_input epoch, const astro::nbody::system_options<R> &gravity, hdf5_options options)
{
    const auto &[softening, solver, opening, shift] = gravity;
    if (shift)
    {
        auto centered = bodies;
        centered.shift_to_barycentric_frame();
        return write_state(path, centered, epoch, {softening, solver, opening}, options);
    }
    const auto scales = bodies.resolved_units();
    const auto time = astro::resolve<R>(epoch, scales);
    const auto settings = std::make_shared<const astro::nbody::run_settings<R>>(
        astro::nbody::run_settings<R>{.name = "Initial conditions",
                                      .method = "initial_conditions",
                                      .initial_dt = 0,
                                      .gravity = astro::nbody::detail::resolve_config(bodies, gravity),
                                      .units = astro::nbody::detail::recording_units(bodies.units(), {}),
                                      .references = astro::nbody::detail::recording_scales(scales),
                                      .system_size = bodies.size(),
                                      .particles = astro::nbody::detail::recorded_particles(bodies, bodies.ids()),
                                      .save_every = 1,
                                      .velocities = true,
                                      .initial = true,
                                      .final = true});
    hdf5_writer<R> file(path, options);
    file.initialize(bodies.ids(), true);
    file.append(time, bodies.initial_state());
    file.set_metadata({settings, time, time, {}, 1, false});
    file.close();
}

/// Recover static unit symbols only for matching physical scales and labels.
/// Custom scales retain neutral labels so no string view borrows file metadata.
inline astro::unit_system restart_units(const astro::nbody::physical_scales &refs,
                                        const astro::nbody::unit_labels &labels)
{
    const auto scales = refs.system();
    for (const auto &preset : {units::si, units::astronomical, units::galactic})
    {
        if (astro::nbody::detail::recording_scales(preset)->system() == scales &&
            astro::nbody::detail::recording_units(preset, {}) == labels)
        {
            return preset;
        }
    }
    return scales;
}
} // namespace detail

/// Save initial particles at epoch zero with the default gravity configuration.
template <class R>
void write(const std::filesystem::path &path, const astro::particle::particle_batch<R> &bodies,
           hdf5_options options = {})
{
    detail::write_state(path, bodies, 0, {}, options);
}

/// Save the full restart state, including epoch and gravitational configuration.
template <class R>
void write(const std::filesystem::path &path, const astro::nbody::initial_conditions<R> &state,
           hdf5_options options = {})
{
    const auto &[bodies, epoch, gravity] = state;
    detail::write_state(path, bodies, epoch, gravity, options);
}

/// Read only the selected frame. Omitting the index requires the original epoch.
template <astro::math::floating_point R = double>
[[nodiscard]] astro::nbody::initial_conditions<R> load(const std::filesystem::path &path,
                                                       std::optional<std::size_t> index = {})
{
    const hdf5_reader<R> file(path);
    const auto &metadata = file.metadata();
    if (!metadata || !file.frame_count() || !file.has_velocities())
    {
        throw std::invalid_argument("Restart needs metadata, positions and velocities");
    }
    const auto &[settings, start, end, counts, samples, interrupted] = *metadata;
    const auto &[gravity, labels, refs, count, particles] = settings->source();
    const auto ids = file.ids();
    if (count != ids.size())
    {
        throw std::invalid_argument("Cannot restart a subset of the system");
    }
    const auto &[time, positions, speeds] = file.frame(index.value_or(0));
    if (!index)
    {
        detail::check_initial(file, time);
    }
    const auto &[G, softening, solver, opening] = gravity;
    const auto scales = refs ? detail::restart_units(*refs, labels) : units::normalized(G);
    auto bodies = astro::particle::particle_batch<R>::restore(scales, ids, [&](std::size_t i) {
        const auto &[id, label, mass, radius] = particles.at(i);
        if (id != ids[i])
        {
            throw std::invalid_argument("Inconsistent particle order");
        }
        return astro::particle::particle<R>{label, mass, radius, positions.at(i), speeds->at(i)};
    });
    return {std::move(bodies), time, {softening, solver, opening}};
}
} // namespace io
