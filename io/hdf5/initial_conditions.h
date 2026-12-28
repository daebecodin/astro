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
#include "io/namespaces.h"
#include "math/throw_if.h"
#include <filesystem>
#include <memory>
#include <optional>
#include <utility>

namespace io::detail
{
/// Write a single Cartesian state using the trajectory layout with no fictitious solve.
template <class R>
void write_state(const std::filesystem::path &path, const particle::particle_batch<R> &bodies,
                 astro::time_input epoch, const nbody::system_options<R> &gravity, hdf5_options options)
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
    const auto settings = std::make_shared<const nbody::run_settings<R>>(
        nbody::run_settings<R>{.name = "Initial conditions",
                               .method = std::string(nbody::initial_state_method),
                               .initial_dt = 0,
                               .gravity = nbody::detail::resolve_config(bodies, gravity),
                               .units = nbody::detail::recording_units(bodies.units(), {}),
                               .references = nbody::detail::recording_scales(scales),
                               .system_size = bodies.size(),
                               .particles = nbody::detail::recorded_particles(bodies, bodies.ids()),
                               .save_every = 1,
                               .velocities = true,
                               .initial = true,
                               .final = true});
    check_new_file(path, frames_bytes<R>(1, bodies.size(), true) + settings_bytes(*settings), options.overwrite);
    save_hdf5<R>(path, options, [&](auto &file) {
        file.initialize(bodies.ids(), true);
        file.append(time, bodies.initial_state());
        file.set_metadata({settings, time, time, {}, 1, false});
    });
}

/// Recover static unit symbols only for matching physical scales and labels.
/// Custom scales retain neutral labels so no string view borrows file metadata.
inline astro::unit_system restart_units(const nbody::physical_scales &refs, const nbody::unit_labels &labels)
{
    const auto scales = refs.system();
    for (const auto &preset : {units::si, units::astronomical, units::galactic})
    {
        if (nbody::detail::recording_scales(preset)->system() == scales &&
            nbody::detail::recording_units(preset, {}) == labels)
        {
            return preset;
        }
    }
    return scales;
}

/// Save initial particles at epoch zero with the default gravity configuration.
template <class R>
void write_file(const std::filesystem::path &path, const particle::particle_batch<R> &bodies, hdf5_options options)
{
    write_state(path, bodies, 0, {}, options);
}

/// Save the full restart state, including epoch and gravitational configuration.
template <class R>
void write_file(const std::filesystem::path &path, const nbody::initial_conditions<R> &state, hdf5_options options)
{
    const auto &[bodies, epoch, gravity] = state;
    write_state(path, bodies, epoch, gravity, options);
}

/// Only an actual sample at the recorded start can be presented as the initial state.
template <class R> void check_initial(const nbody::run_metadata<R> &run, R time)
{
    astro::throw_if(time != run.start_time, "Initial epoch is missing or unverifiable. Inspect frame 0 explicitly.");
}

/// Read only the selected frame. Omitting the index requires the original epoch.
template <math::floating_point R>
[[nodiscard]] nbody::initial_conditions<R> load_state(const std::filesystem::path &path,
                                                      std::optional<std::size_t> index)
{
    const hdf5_reader<R> file(path);
    const auto &run = complete_run(file, "Restart needs metadata, positions and velocities");
    const auto &[gravity, labels, refs, count, particles] = run.settings->source();
    const auto ids = file.ids();
    astro::throw_if(count != ids.size(), "Cannot restart a subset of the system");
    const auto &[time, positions, speeds] = file.frame(index.value_or(0));
    if (!index)
    {
        check_initial(run, time);
    }
    const auto &[G, softening, solver, opening] = gravity;
    const auto scales = refs ? restart_units(*refs, labels) : units::normalized(G);
    auto bodies = particle::particle_batch<R>::restore(scales, ids, [&](std::size_t i) {
        const auto &[id, label, mass, radius] = particles.at(i);
        astro::throw_if(id != ids[i], "Inconsistent particle order");
        return particle::particle<R>{label, mass, radius, positions.at(i), speeds->at(i)};
    });
    return {std::move(bodies), time, {softening, solver, opening}};
}
} // namespace io::detail
