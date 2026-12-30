/** @file
 * Save, reuse and restart simulations with FITS files.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "fits/fits_reader.h"
#include "fits/fits_table.h"
#include "fits/fits_writer.h"
#include "initial_state.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include "options.h"
#include "reports/trajectory.h"
#include "run.h"
#include "state_units.h"
#include "tables/particle_reader.h"

#include <filesystem>
#include <memory>
#include <optional>
#include <stdexcept>
#include <utility>

namespace io
{
class fits;

/** One run and how to save it. Only the duration is required. */
struct fits_run
{
    astro::time_input duration;
    nbody::run_options sampling{}; /**< What to save, and where the run stops. */
    bool overwrite = false;        /**< Run again and replace the file, whatever it holds. */
};

/** Summarize a saved run like print(history), or list the particles of a file without times. */
void print(const fits &file, format fmt = {});

/** Print one saved frame, as in print(file, {.index = 3}). This reads only that frame. */
void print(const fits &file, frame_options options);

/**
 * One FITS file with the particles of a system or a trajectory. Each call opens the file and closes it again.
 * Existing files are never replaced unless `overwrite` is set.
 *
 * Examples and tables: https://daebecodin.github.io/astro/files/fits/
 */
class fits
{
    std::filesystem::path path_;

    /** Tell a trajectory from a file of particles. */
    [[nodiscard]] bool holds_trajectory() const
    {
        return detail::fits_file::open(path_).has(fits_schema::trajectory);
    }

    /** Without `units`, the state keeps those of the file. */
    template <math::floating_point R>
    [[nodiscard]] nbody::initial_conditions<R> load_state(const std::optional<astro::unit_system> &units,
                                                          load_options options) const
    {
        if (!holds_trajectory())
        {
            astro::throw_if<std::out_of_range>(options.index.value_or(0) != 0,
                                               "A FITS file without times holds only the state with index 0");
            const auto file = detail::fits_file::open(path_);
            return {.particles = detail::read_particles<R>(detail::fits_particles<R>(file), units)};
        }
        const auto state = detail::load_state<R>(detail::fits_reader<R>(path_), options.index);
        return units ? detail::convert_state(state, *units) : state;
    }

  public:
    /** Name the file. This does not touch the disk. */
    explicit fits(std::filesystem::path path) : path_(std::move(path))
    {
    }

    /** Check whether the file exists at the time of the call. */
    [[nodiscard]] bool exists() const
    {
        return std::filesystem::exists(path_);
    }

    /**
     * Read the complete trajectory with its settings and step data.
     * Throws if PARTICLES, RUN or TRAJECTORY is missing, and names the table.
     */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read() const
    {
        return detail::fits_reader<R>(path_).read();
    }

    /**
     * Load one complete state for make_sim(): the start of the run, or the saved frame `index`.
     * A file of particles starts at epoch zero with the default gravity settings, and throws if MASS, X or VX has no
     * unit, because G depends on the units.
     *
     * Details: https://daebecodin.github.io/astro/files/fits/
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(load_options options = {}) const
    {
        return load_state<R>({}, options);
    }

    /**
     * Load one complete state in other units, together with its epoch and softening.
     * In a file of particles, plain numbers already use `units`.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return load_state<R>(units, options);
    }

    /**
     * Write one row per particle, in the units of the batch, or as plain numbers if a unit has no common symbol.
     * A failed write leaves no partial file and keeps an existing one as it was.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, fits_options options = {}) const
    {
        detail::save_fits(path_, options, 0, [&](const std::filesystem::path &path) {
            auto file = detail::fits_file::create(path);
            detail::write_particles(file, bodies);
            file.close();
        });
    }

    /** Save particles together with their epoch and gravity settings, as a trajectory with one time. */
    template <math::floating_point R>
    void write(const nbody::initial_conditions<R> &state, fits_options options = {}) const
    {
        write(detail::state_history(state), options);
    }

    /**
     * Save a complete trajectory with its run settings and step data.
     * Throws if it has no settings, because no file could then restart or measure it.
     */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, fits_options options = {}) const
    {
        const auto &metadata = history.metadata();
        const auto settings = metadata ? metadata->settings : nullptr;
        astro::throw_if(!settings, "A FITS file needs the run settings of a trajectory, and this one has none");
        detail::save_fits(path_, options, detail::recording_bytes(history), [&](const std::filesystem::path &path) {
            detail::fits_writer<R> file(path, settings);
            file.write(history);
            file.close();
        });
    }

    /**
     * Integrate a copy of `sim` into the file, unless the file already holds this run. Throws if it holds another one.
     * An unfinished run stays in `name.partial.fits`.
     *
     * Details: https://daebecodin.github.io/astro/files/fits/
     */
    template <math::floating_point R, class Solver>
    void run(const nbody::simulation<R, Solver> &sim, fits_run request) const
    {
        auto &[duration, sampling, overwrite] = request;
        const auto open = [](const std::filesystem::path &path) { return detail::fits_reader<R>(path); };
        const auto create = [](const std::filesystem::path &path, const auto &settings) {
            return std::make_unique<detail::fits_writer<R>>(path, settings);
        };
        detail::run_to_file(path_, sim, duration, std::move(sampling), overwrite, {}, open, create);
    }

    friend void print(const fits &file, format fmt);
    friend void print(const fits &file, frame_options options);
};

inline void print(const fits &file, format fmt)
{
    if (!file.holds_trajectory())
    {
        return print(file.load().particles, fmt);
    }
    detail::print_recording(detail::fits_reader<double>(file.path_), fmt);
}

inline void print(const fits &file, frame_options options)
{
    const auto &[index, fmt] = options;
    detail::print_frame(detail::fits_reader<double>(file.path_), index, fmt);
}
} // namespace io
