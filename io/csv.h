/** @file
 * Save, reuse and restart simulations with CSV files.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "csv/csv_reader.h"
#include "csv/csv_writer.h"
#include "csv/particle_writer.h"
#include "csv/run_reader.h"
#include "csv/run_writer.h"
#include "csv/settings_recovery.h"
#include "initial_state.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include "options.h"
#include "reports/trajectory.h"
#include "run.h"
#include "state_units.h"
#include "tables/particle_reader.h"

#include <filesystem>
#include <format>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

namespace io
{
class csv;

/** One run and how to save it. Only the duration is required. */
struct csv_run
{
    astro::time_input duration;
    nbody::run_options sampling{}; /**< What to save, and where the run stops. */
    bool overwrite = false;        /**< Run again and replace the files, whatever they hold. */
};

/** Summarize a saved run like print(history), or list the particles of a file without times. */
void print(const csv &file, format fmt = {});

/** Print one saved frame, as in print(file, {.index = 3}). This reads all lines before it. */
void print(const csv &file, frame_options options);

/**
 * One CSV file, identified by its path. It holds the particles of a system or a trajectory.
 *
 * A file of particles has one line for each of them:
 *
 *     id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
 *     0,Sun,1,695700,0,0,0,0,0,0
 *     1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
 *
 *     const auto start = io::csv("solar_system.csv").load(units::astronomical);
 *     const auto sim = make_sim(start, fixed::leapfrog(days(1)));
 *
 * A trajectory has one line for each particle and saved time:
 *
 *     time [yr],id,name,mass [Msun],radius [AU],x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]
 *     0,0,Sun,1,0.00465,0,0,0,0,0,0
 *     0,1,Earth,3.003e-06,4.26e-05,1,0,0,0,6.282,0
 *
 *     const io::csv file("orbit.csv");
 *     file.run(sim, {.duration = years(1)});
 *     const auto history = file.read();
 *
 * The settings of the run are in `orbit.run.csv`, and step data goes to `orbit.diagnostics.csv` if the
 * run saves any. These files belong together, so move and copy them together.
 *
 * Creating the object does not touch the disk. Existing files are never replaced unless
 * `overwrite` is set.
 */
class csv
{
    std::filesystem::path path_;

    /** Without `units`, the state keeps those of the file. */
    template <math::floating_point R>
    [[nodiscard]] nbody::initial_conditions<R> load_state(const std::optional<astro::unit_system> &units,
                                                          load_options options) const
    {
        if (!detail::holds_trajectory(path_))
        {
            astro::throw_if<std::out_of_range>(options.index.value_or(0) != 0,
                                               "A CSV file without times holds only the state with index 0");
            return {.particles = detail::read_particles<R>(detail::csv_reader(path_), units)};
        }
        if (!std::filesystem::exists(detail::companion_path(path_, csv_schema::run_file)))
        {
            return detail::load_frame<R>(path_, units, options.index.value_or(0));
        }
        const detail::run_reader<R> file(path_);
        const auto state = detail::load_state<R>(file, options.index);
        return units ? detail::convert_state(state, *units) : state;
    }

    /** CSV files lose the spaces around a name, so such a run would not be recognized again. */
    static void check_names(const auto &bodies)
    {
        for (const auto &name : bodies.names())
        {
            if (name.find_first_of(" \t") == 0 || (!name.empty() && name.find_last_of(" \t") == name.size() - 1))
            {
                throw std::invalid_argument(
                    std::format("The name '{}' starts or ends with a space, which a CSV file does not keep", name));
            }
        }
    }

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
     * Read a trajectory with one line per particle and time.
     *
     * With `orbit.run.csv` next to it, this returns the complete run: settings, masses and step data.
     * The files must match, or this throws.
     *
     * Without that file, for example for a trajectory from another program:
     *
     * - Only the frames are read. `name`, `mass` and `radius` are checked, but a trajectory without
     *   settings has no place for them. Energies therefore throw.
     * - The units are those of `time` and `x`. Other columns are converted to them. The file has to
     *   name all of its units or none, and without any the numbers stay plain.
     *
     * In both cases, every time needs the same particles, in any order, and the times must increase.
     * `time` and the position are required. The velocity is optional, but only as a whole. Without an
     * `id` column, the particles of each time are numbered from zero.
     */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read() const
    {
        return detail::run_reader<R>(path_).read();
    }

    /**
     * Load one complete state, ready for make_sim().
     *
     *     file.load()                  the start of the run, which must be in the file
     *     file.load({.index = 5})      a saved frame, counted from zero
     *
     * A trajectory without its `orbit.run.csv` works as well if it has masses and velocities. The time
     * of the frame is then the epoch. A file without a time column holds only particles, at epoch zero.
     *
     * In both cases nothing in the file tells the gravity settings, so the state has the default ones.
     * If the run used softening or another gravity method, set it again. For these files:
     *
     * - The first line names the columns, in any order. Mass, position and velocity are required.
     *   Without an `id` column, the particles are numbered from zero.
     * - The units are those of `mass`, `x` and `vx`. Every column has to name its unit, as in `x [AU]`,
     *   and the velocity needs the same length as the position. Otherwise this throws, because G
     *   depends on the units and a guess could change the physics. Use load(units) for such a file.
     * - Positions and velocities are taken as written, without moving the center of mass.
     *
     * A problem in the file throws std::invalid_argument. The message names the line and the column.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(load_options options = {}) const
    {
        return load_state<R>({}, options);
    }

    /**
     * Load one complete state in other units, as in `file.load(units::si)`.
     *
     * The state of a run is converted together with its epoch and softening. In a file of particles,
     * columns that name a unit are converted, and plain numbers already use these units. A `gm` column
     * with G times the mass can then replace the `mass` column.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return load_state<R>(units, options);
    }

    /**
     * Write one particle per line, in the units of the batch.
     *
     * The file names these units, and load() then returns exactly the same batch. If one of them has no
     * common symbol, as in a normalized system, the file holds plain numbers instead. Pass the same
     * units to load() in that case, because nothing can check them.
     *
     * The data goes to a temporary file that is renamed when it is complete. A failed write throws
     * std::filesystem::filesystem_error, leaves no partial file and keeps an existing one as it was.
     * With `overwrite`, the settings and step data of an earlier trajectory are removed as well.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, csv_options options = {}) const
    {
        detail::save_csv(path_, options, [&](const std::filesystem::path &path) {
            detail::text_file file(path);
            detail::write_rows(file.stream, bodies);
            file.close();
        });
    }

    /** Save particles together with their epoch and gravity settings, as a trajectory with one time. */
    template <math::floating_point R>
    void write(const nbody::initial_conditions<R> &state, csv_options options = {}) const
    {
        write(detail::state_history(state), options);
    }

    /**
     * Save a trajectory with one line per particle and time, in the units of the recording.
     *
     * Its settings and step data go to their own files. A trajectory that was put together by hand has
     * no settings, so only its frames are saved. Files and errors work as above.
     */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, csv_options options = {}) const
    {
        const auto &metadata = history.metadata();
        const auto settings = metadata ? metadata->settings : nullptr;
        const auto scales =
            history.has_physical_units() ? nbody::detail::recording_scales(history.units()) : std::nullopt;
        detail::save_csv(path_, options, [&](const std::filesystem::path &path) {
            detail::run_writer<R> file(path, settings, scales);
            file.write(history);
            file.close();
        });
    }

    /**
     * Make sure that the file holds this run, and integrate only if it does not.
     *
     *     file.run(sim, {.duration = years(2), .sampling = {.save = every(days(10))}});
     *
     * This works like io::hdf5::run(). Recognizing a finished run reads every line of the file, because
     * anybody can edit it. An unfinished run stays in `name.partial.csv` and its companions.
     *
     * If `orbit.run.csv` is missing, nothing tells which run the file holds. This then integrates again
     * and compares every frame. If all are the same, it adds the missing file. Otherwise it throws at the
     * first difference and changes nothing.
     */
    template <math::floating_point R, class Solver>
    void run(const nbody::simulation<R, Solver> &sim, csv_run request) const
    {
        auto &[duration, sampling, overwrite] = request;
        check_names(sim.system().particles());
        if (!overwrite && exists() && !std::filesystem::exists(detail::companion_path(path_, csv_schema::run_file)))
        {
            return detail::recover_settings(path_, sim, duration, detail::plan_run(sim, duration, std::move(sampling)));
        }
        const auto open = [](const std::filesystem::path &path) { return detail::run_reader<R>(path); };
        const auto create = [](const std::filesystem::path &path, const auto &settings) {
            return std::make_unique<detail::run_writer<R>>(path, settings);
        };
        detail::run_to_file(path_, sim, duration, std::move(sampling), overwrite,
                            {csv_schema::run_file, csv_schema::diagnostics_file}, open, create);
    }

    friend void print(const csv &file, format fmt);
    friend void print(const csv &file, frame_options options);
};

inline void print(const csv &file, format fmt)
{
    if (!detail::holds_trajectory(file.path_))
    {
        return print(file.load().particles, fmt);
    }
    const detail::run_reader<double> run(file.path_);
    if (run.metadata())
    {
        return detail::print_recording(run, fmt);
    }
    print(file.read(), fmt);
}

inline void print(const csv &file, frame_options options)
{
    const auto &[index, fmt] = options;
    detail::print_frame(detail::run_reader<double>(file.path_), index, fmt);
}
} // namespace io
