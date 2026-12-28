/** @file
 * Validate an existing trajectory before reuse and create new recordings safely.
 */
#pragma once

#include "hdf5_reader.h"
#include "hdf5_writer.h"
#include "core/simulation/simulation.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include <algorithm>
#include <filesystem>
#include <optional>
#include <system_error>

namespace io::detail
{
/// Require the same gravity calculation, unit labels and physical reference scales.
template <class R>
void check_recorded_system(const nbody::system<R> &system, const nbody::system_config<R> &gravity,
                           const nbody::unit_labels &labels,
                           const std::optional<nbody::physical_scales> &refs)
{
    astro::throw_if(gravity != system.config(), "HDF5 recording uses different gravity settings");

    const auto scales = nbody::detail::recording_scales(system.units());
    astro::throw_if(labels != nbody::detail::recording_units(system.particles().units(), {}) || refs != scales,
                    "HDF5 recording uses different units");
}

/// Match the complete first frame, including the order of stable particle IDs.
template <class R, class Solver>
void check_recorded_state(const hdf5_reader<R> &file, const nbody::simulation<R, Solver> &sim,
                          const std::vector<nbody::recorded_particle<R>> &particles)
{
    const auto &bodies = sim.system().particles();
    const auto ids = bodies.ids();
    astro::throw_if(particles.size() != ids.size() || !std::ranges::equal(file.ids(), ids),
                    "HDF5 recording has different particle IDs");
    const auto &[time, positions, velocities] = file.frame(0);
    astro::throw_if(time != sim.time() || !velocities, "HDF5 recording lacks the requested initial state");
    const auto &[initial_positions, initial_velocities] = sim.state();
    astro::throw_if(particles != nbody::detail::recorded_particles(bodies, ids) ||
                    positions != initial_positions || *velocities != initial_velocities,
                    "HDF5 recording has different initial particle data");
}

/**
 * Check that a recording stops at the requested time, using the solvers' own roundoff rule.
 *
 * The tolerance scales with the last recorded step. The configured initial step is unsuitable
 * because it can exceed the whole run, which would make very different durations look equal.
 * Comparing with a tolerance also keeps older files usable, since their final time can miss
 * the target by accumulated roundoff.
 *
 * Fewer than two frames means that no step was recorded, so no duration can match.
 */
template <class R> bool ends_at(const hdf5_reader<R> &file, R end, R target)
{
    const auto frames = file.frame_count();
    if (frames < 2)
    {
        return false;
    }
    const auto &[previous, positions, velocities] = file.frame(frames - 2);
    return ode::detail::solve_done(end, end - previous, target);
}

/// Reject conflicts before materializing the full trajectory. Always use the same open file for validation and read.
template <class R, class Solver>
auto reuse_recording(const hdf5_reader<R> &file, const nbody::simulation<R, Solver> &sim, R target)
{
    const auto &[settings, start, end, counts, samples, interrupted] =
        complete_run(file, "Expected an HDF5 trajectory with metadata and velocities");
    const auto &[name, method, dt, adaptive] = settings->solver();
    const auto &[gravity, labels, refs, size, particles] = settings->source();
    const auto &[every, interval, schedule] = settings->cadence();
    const auto &[velocities, initial, final] = settings->contents();
    const auto &solver = sim.solver();
    const bool same_integrator = method == solver.get_method() && name == solver.get_name();
    const bool same_steps = dt == solver.get_dt() && adaptive == nbody::detail::make_adaptive_settings<R>(solver);
    astro::throw_if(!same_integrator || !same_steps,
                    "HDF5 recording uses a different integrator or solver settings");

    const bool finished = !interrupted && initial && final;
    const bool every_step = every == 1 && !interval && schedule.empty() && samples - 1 == counts.accepted;
    const bool every_particle = size == file.particle_count();
    astro::throw_if(!finished || !every_step || !every_particle,
                    "Expected a complete HDF5 recording of every accepted step");
    astro::throw_if(start != sim.time() || !ends_at(file, end, target),
                    "HDF5 recording has a different initial epoch or duration");
    check_recorded_system(sim.system(), gravity, labels, refs);
    check_recorded_state(file, sim, particles);
    auto history = file.read();
    astro::throw_if(history.time(samples - 1) != end, "HDF5 recording is missing its final state");
    return history;
}

/**
 * Save a complete trajectory and close the file before returning.
 *
 * The final size is known without compression, so it is checked before the file is opened. A
 * trajectory that does not fit leaves no partial file, and an existing recording stays intact.
 * With compression, the writer checks the space for one batch at a time.
 */
template <class R>
void write_file(const std::filesystem::path &path, const nbody::trajectory<R> &history, hdf5_options options)
{
    if (!options.compression)
    {
        check_new_file(path, recording_bytes(history), options.overwrite);
    }
    hdf5_writer<R> file(path, options);
    file.write(history);
    file.close();
}

/**
 * Verify that a new file can be created before starting a long run.
 *
 * This creates the file exclusively and removes it at once. A missing folder or a permission
 * problem is reported before any integration. Nothing stays on disk during the run, so
 * interrupting it leaves no empty file that a later call would mistake for a recording.
 *
 * Exclusive creation fails if the path exists, so this never removes someone else's file.
 */
template <class R> void check_writable(const std::filesystem::path &path)
{
    hdf5_writer<R>(path).close();
    std::filesystem::remove(path);
}

/**
 * Save a finished trajectory to a new file, or leave no file at all.
 *
 * If writing or closing throws, the partial file is closed, removed and the original exception
 * is rethrown. A failure to remove it is ignored so it cannot hide the original error.
 */
template <class R> void write_new(const std::filesystem::path &path, const nbody::trajectory<R> &history)
{
    /* Open before the guarded save: a file that appeared during the run belongs to someone else. */
    auto file = std::make_optional<hdf5_writer<R>>(path);
    const auto save = [&] {
        file->write(history);
        file->close();
    };
    const auto remove_partial_file = [&] {
        file.reset();
        std::error_code ignored;
        std::filesystem::remove(path, ignored);
    };
    astro::detail::cleanup_on_failure(save, remove_partial_file);
}
} // namespace io::detail
