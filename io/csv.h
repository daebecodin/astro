/** @file
 * Load and save particles and trajectories as CSV files.
 */
#pragma once

#include "csv/csv_writer.h"
#include "csv/particle_reader.h"
#include "csv/particle_writer.h"
#include "csv/trajectory_reader.h"
#include "csv/trajectory_writer.h"
#include "io/namespaces.h"

#include <filesystem>
#include <ostream>
#include <utility>

namespace io
{
/**
 * One CSV file, identified by its path. It holds the particles of a system or a trajectory.
 *
 * A file of particles has one line for each of them:
 *
 *     id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
 *     0,Sun,1,695700,0,0,0,0,0,0
 *     1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
 *
 *     const auto bodies = io::csv("solar_system.csv").load(units::astronomical);
 *     auto sim = make_sim(bodies, fixed::leapfrog(days(1)));
 *
 * A trajectory has one line for each particle and saved time:
 *
 *     time [yr],id,name,x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]
 *     0,0,Sun,0,0,0,0,0,0
 *     0,1,Earth,1,0,0,0,6.282,0
 *
 *     const auto history = sim.run(years(1));
 *     io::csv("orbit.csv").write(history);
 *
 * Creating the object does not touch the disk. Existing files are never replaced unless
 * `overwrite` is set.
 */
class csv
{
    std::filesystem::path path_;

  public:
    explicit csv(std::filesystem::path path) : path_(std::move(path))
    {
    }

    /** Check whether the file exists at the time of the call. */
    [[nodiscard]] bool exists() const
    {
        return std::filesystem::exists(path_);
    }

    /**
     * Read one particle per line into a batch with these units.
     *
     * - The first line names the columns, in any order. Mass, position and velocity are required.
     *   Without an `id` column, the particles are numbered from zero.
     * - A column can name its unit, as in `x [AU]`. Without one, its numbers use `units`.
     * - A `gm` column with G times the mass can replace the `mass` column.
     * - Positions and velocities are taken as written, without moving the center of mass.
     *
     * A problem in the file throws std::invalid_argument. The message names the line and the column.
     */
    template <math::floating_point R = double>
    [[nodiscard]] particle::particle_batch<R> load(astro::unit_system units) const
    {
        return detail::load_particles<R>(path_, units);
    }

    /**
     * Read a trajectory with one line per particle and time, converted to these units.
     *
     * - Every time needs the same particles, in any order, and the times must increase.
     * - `time` and the position are required. The velocity is optional, but only as a whole.
     * - Without an `id` column, the particles of each time are numbered from zero.
     * - Units and errors work as in load().
     *
     * A CSV file has no run settings, and without them a trajectory has no names, masses or units.
     * Frames, paths, plots and distances still work. Energies and physical(history) do not, so save
     * the run as HDF5 for those.
     */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read(astro::unit_system units) const
    {
        return detail::load_trajectory<R>(path_, units);
    }

    /**
     * Write one particle per line, in the units of the batch.
     *
     * Loading the file with the same units returns exactly the same numbers. A unit without a common
     * symbol, such as a normalized one, is not named in the file and cannot be checked later.
     *
     * A failed write throws std::filesystem::filesystem_error and leaves no partial file. With
     * `overwrite`, the previous file is erased first, so it is lost in that case.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, csv_options options = {}) const
    {
        detail::save_csv(path_, options, [&](std::ostream &out) { detail::write_rows(out, bodies); });
    }

    /**
     * Write one line per particle and saved time, in the units of the recording.
     *
     * Names and velocities are written if they were recorded. Masses, diagnostics and run settings
     * are not, so use HDF5 to continue or reuse a run. Files and errors work as above.
     */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, csv_options options = {}) const
    {
        detail::save_csv(path_, options, [&](std::ostream &out) { detail::write_rows(out, history); });
    }
};
} // namespace io
