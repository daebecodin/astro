/** @file
 * Load and save initial conditions as CSV files.
 */
#pragma once

#include "csv/particle_reader.h"
#include "csv/particle_writer.h"
#include "io/namespaces.h"

#include <filesystem>
#include <utility>

namespace io
{
/**
 * One CSV file, identified by its path. It holds one particle per line.
 *
 *     id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
 *     0,Sun,1,695700,0,0,0,0,0,0
 *     1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
 *
 *     const auto bodies = io::csv("solar_system.csv").load(units::astronomical);
 *     auto sim = make_sim(bodies, fixed::leapfrog(days(1)));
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
     * Write one particle per line, in the units of the batch.
     *
     * Loading the file with the same units returns exactly the same numbers. Normalized and custom
     * units have no symbol, so the file does not name them and cannot check them later.
     *
     * A failed write throws std::filesystem::filesystem_error and leaves no partial file. With
     * `overwrite`, the previous file is erased first, so it is lost in that case.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, csv_options options = {}) const
    {
        detail::write_particles(path_, bodies, options);
    }
};
} // namespace io
