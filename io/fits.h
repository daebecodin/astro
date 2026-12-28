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

#include <algorithm>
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
 * One FITS file, identified by its path. It holds the particles of a system or a trajectory.
 *
 *     const io::fits file("orbit.fits");
 *     file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2)});
 *     const auto history = file.read();
 *
 * Astronomy programs such as TOPCAT, DS9 and Astropy open these files directly. The numbers are in
 * tables with a unit for each column:
 *
 *     PARTICLES      one row per particle: ID, NAME, MASS and RADIUS
 *     RUN            one row with all settings and counters, such as SOLVER_RTOL
 *     TRAJECTORY     one row per saved time: TIME, and X, Y, Z, VX, VY, VZ as lists over the particles
 *     DIAGNOSTICS    one row per sample of the step data, only if the run saves any
 *
 * A file of particles has only PARTICLES, which then also has the columns X to VZ.
 *
 * Creating the object does not touch the disk. Each call opens the file and closes it again before
 * returning. Existing files are never replaced unless `overwrite` is set.
 */
class fits
{
    std::filesystem::path path_;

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
     *
     * A file from another program works too if it has the tables TRAJECTORY and PARTICLES, with at
     * least TIME, X, Y, Z and ID. Without RUN it has no settings, so energies throw. Its units are those
     * of TIME and X, and it has to name all of its units or none.
     */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read() const
    {
        return detail::fits_reader<R>(path_).read();
    }

    /**
     * Load one complete state, ready for make_sim().
     *
     *     file.load()                  the start of the run, which must be in the file
     *     file.load({.index = 5})      a saved frame, counted from zero
     *
     * A file of particles gives a state with epoch zero and the default gravity settings. Its units are
     * those of MASS, X and VX. If one is missing, this throws, because G depends on the units and a
     * guess could change the physics. Use load(units) for such a file.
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
     * columns that name a unit are converted, and plain numbers already use these units.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return load_state<R>(units, options);
    }

    /**
     * Write one row per particle, in the units of the batch.
     *
     * The file names these units, and load() then returns exactly the same batch. If one of them has no
     * common symbol, as in a normalized system, the file holds plain numbers instead. Pass the same
     * units to load() in that case, because nothing can check them.
     *
     * The data goes to a temporary file that is renamed when it is complete. A failed write leaves no
     * partial file, and with `overwrite` the previous file stays as it was. This holds for everything
     * that write() can save.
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

    /** Save a complete trajectory with its run settings and step data. */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, fits_options options = {}) const
    {
        const auto &metadata = history.metadata();
        const auto settings = metadata ? metadata->settings : nullptr;
        const auto scales =
            history.has_physical_units() ? nbody::detail::recording_scales(history.units()) : std::nullopt;
        detail::save_fits(path_, options, detail::recording_bytes(history), [&](const std::filesystem::path &path) {
            detail::fits_writer<R> file(path, settings, scales);
            file.write(history);
            file.close();
        });
    }

    /**
     * Make sure that the file holds this run, and integrate only if it does not.
     *
     *     file.run(sim, {.duration = years(2), .sampling = {.save = every(days(10))}});
     *
     * This works like io::hdf5::run(). An unfinished run stays in `name.partial.fits`. If the program is
     * killed, that file ends with the last full batch of up to 4,096 frames, and has no step data.
     */
    template <math::floating_point R, class Solver>
    void run(const nbody::simulation<R, Solver> &sim, fits_run request) const
    {
        auto &[duration, sampling, overwrite] = request;
        const auto padded = [](const std::string &name) { return name.ends_with(' '); };
        astro::throw_if(std::ranges::any_of(sim.system().particles().names(), padded),
                        "A FITS file does not keep a space at the end of a name");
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
