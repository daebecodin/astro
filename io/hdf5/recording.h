/** @file
 * Validate an existing trajectory before reuse and create new recordings safely.
 */
#pragma once

#include "hdf5_reader.h"
#include "hdf5_writer.h"
#include "core/simulation/simulation.h"
#include <algorithm>
#include <filesystem>
#include <optional>
#include <system_error>

namespace io::detail
{
/// Require the same gravity calculation, unit labels and physical reference scales.
template <class R>
void check_recorded_system(const astro::nbody::system<R> &system, const astro::nbody::system_config<R> &gravity,
                           const astro::nbody::unit_labels &labels,
                           const std::optional<astro::nbody::physical_scales> &refs)
{
    if (gravity != system.config())
    {
        throw std::invalid_argument("HDF5 recording uses different gravity settings");
    }

    const auto scales = astro::nbody::detail::recording_scales(system.units());
    if (labels != astro::nbody::detail::recording_units(system.particles().units(), {}) || refs != scales)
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
    if (particles != astro::nbody::detail::recorded_particles(bodies, ids) || positions != initial_positions ||
        *velocities != initial_velocities)
    {
        throw std::invalid_argument("HDF5 recording has different initial particle data");
    }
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
    return astro::ode::detail::solve_done(end, end - previous, target);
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
    const auto &[name, method, dt, adaptive] = settings->solver();
    const auto &[gravity, labels, refs, size, particles] = settings->source();
    const auto &[every, interval, schedule] = settings->cadence();
    const auto &[velocities, initial, final] = settings->contents();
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
    if (start != sim.time() || !ends_at(file, end, target))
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
template <class R> void write_new(const std::filesystem::path &path, const astro::nbody::trajectory<R> &history)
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
