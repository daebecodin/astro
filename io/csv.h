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
 * One CSV file with the particles of a system or a trajectory. The settings and step data of a run are in
 * files next to it. Existing files are never replaced unless `overwrite` is set.
 *
 * Examples: https://daebecodin.github.io/astro/files/csv/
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

  public:
    /** Name the file. This does not touch the disk. */
    explicit csv(std::filesystem::path path) : path_(std::move(path))
    {
    }

    /** Check whether the file exists at the time of the call. */
    [[nodiscard]] bool exists() const
    {
        return std::filesystem::exists(path_);
    }

    /**
     * Read a trajectory, with its settings and step data if `orbit.run.csv` is there. Throws if the files do not match.
     * Without that file, the units are those of `time` and `x`, and the masses are lost, so energies throw.
     *
     * Details: https://daebecodin.github.io/astro/files/csv/
     */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read() const
    {
        return detail::run_reader<R>(path_).read();
    }

    /**
     * Load one complete state for make_sim(): the start of the run, or the saved frame `index`.
     * Without `orbit.run.csv`, gravity has its default settings and every column has to name its unit.
     * A problem in the file throws std::invalid_argument, and the message names the line and the column.
     *
     * Details: https://daebecodin.github.io/astro/files/csv/
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(load_options options = {}) const
    {
        return load_state<R>({}, options);
    }

    /**
     * Load one complete state in other units, together with its epoch and softening.
     * In a file of particles, plain numbers already use `units`, and a `gm` column can replace `mass`.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return load_state<R>(units, options);
    }

    /**
     * Write one particle per line, in the units of the batch, or as plain numbers if a unit has no common symbol.
     * A failed write throws std::filesystem::filesystem_error and keeps an existing file as it was.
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
     * Save a trajectory in the units of the recording. Its settings and step data go to their own files, if it has any.
     * Errors and `overwrite` work as for a batch.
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
     * Integrate a copy of `sim` into the file, unless the file already holds this run. Throws if it holds another one.
     * If only `orbit.run.csv` is missing, this integrates again, compares every frame and adds the missing file.
     *
     * Details: https://daebecodin.github.io/astro/files/csv/
     */
    template <math::floating_point R, class Solver>
    void run(const nbody::simulation<R, Solver> &sim, csv_run request) const
    {
        auto &[duration, sampling, overwrite] = request;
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
