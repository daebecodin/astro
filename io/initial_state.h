/** @file
 * Save and restore one complete simulation state for a restart, in any file format.
 *
 * A saved state is an ordinary recording with a single frame. It uses the method label
 * "initial_conditions" and zero steps, so every trajectory reader can open it. Loading returns
 * the particles, epoch and gravity options. The integrator and its step history are not stored,
 * so a restart always begins with a fresh solver.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "io/namespaces.h"
#include "math/throw_if.h"

#include <cstddef>
#include <memory>
#include <optional>
#include <string>
#include <utility>

namespace io::detail
{
/** Turn a state into a recording of one frame, without a solver. */
template <math::floating_point R> [[nodiscard]] nbody::trajectory<R> state_history(nbody::initial_conditions<R> state)
{
    auto &[bodies, epoch, gravity] = state;
    if (std::exchange(gravity.shift_to_barycentric_frame, false))
    {
        bodies.shift_to_barycentric_frame();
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
    nbody::trajectory<R> history(bodies.ids(), true);
    history.append(time, bodies.initial_state());
    history.set_metadata({settings, time, time, {}, 1, false});
    return history;
}

/** Return the run summary of a file whose frames can restore a full state, or throw with `message`. */
[[nodiscard]] const auto &complete_run(const auto &file, const char *message)
{
    const auto &metadata = file.metadata();
    astro::throw_if(!metadata || !file.frame_count() || !file.has_velocities(), message);
    return *metadata;
}

/**
 * Recover static unit symbols only for matching physical scales and labels.
 * Custom scales retain neutral labels so no string view borrows file metadata.
 */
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

/**
 * Restore the state of one frame. `file` is an open recording of any format.
 *
 * Omitting the index requires the original epoch: only an actual sample at the recorded start can be
 * presented as the initial state.
 */
template <math::floating_point R>
[[nodiscard]] nbody::initial_conditions<R> load_state(const auto &file, std::optional<std::size_t> index)
{
    const auto &run = complete_run(file, "Restart needs metadata, positions and velocities");
    const auto &[gravity, labels, refs, count, particles] = run.settings->source();
    const auto ids = file.ids();
    astro::throw_if(count != ids.size(), "Cannot restart a subset of the system");
    const auto &[time, positions, speeds] = file.frame(index.value_or(0));
    astro::throw_if(!index && time != run.start_time,
                    "Initial epoch is missing or unverifiable. Inspect frame 0 explicitly.");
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
