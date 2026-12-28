/** @file
 * Save, reuse and restart simulations with HDF5 files.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "hdf5/hdf5_reader.h"
#include "hdf5/hdf5_writer.h"
#include "initial_state.h"
#include "io/namespaces.h"
#include "options.h"
#include "reports/trajectory.h"
#include "run.h"
#include "state_units.h"

#include <filesystem>
#include <memory>
#include <utility>

namespace io
{
class hdf5;

/** One run and how to save it. Only the duration is required. */
struct hdf5_run
{
    astro::time_input duration;
    nbody::run_options sampling{}; /**< What to save, and where the run stops. */
    unsigned compression = 0;      /**< As in hdf5_options. */
    bool overwrite = false;        /**< Run again and replace the file, whatever it holds. */
    bool flush_on_record = true;
};

/** Summarize a saved run, like print(history). This reads only the settings and counters. */
void print(const hdf5 &file, format fmt = {});

/** Print one saved frame, as in print(file, {.index = 3}). This reads only that frame. */
void print(const hdf5 &file, frame_options options);

/**
 * One HDF5 file, identified by its path.
 *
 *     const io::hdf5 file("binary.h5");
 *     file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2)});
 *     const auto history = file.read();
 *
 * Creating the object does not touch the disk. Each call opens the file and closes it again
 * before returning. Existing files are never replaced unless `overwrite` is set.
 */
class hdf5
{
    std::filesystem::path path_;

  public:
    explicit hdf5(std::filesystem::path path) : path_(std::move(path))
    {
    }

    /** Check whether the file exists at the time of the call. */
    [[nodiscard]] bool exists() const
    {
        return std::filesystem::exists(path_);
    }

    /** Read the complete trajectory and its run settings into memory. */
    template <math::floating_point R = double> [[nodiscard]] nbody::trajectory<R> read() const
    {
        return hdf5_reader<R>(path_).read();
    }

    /**
     * Load one complete state, ready for make_sim().
     *
     *     file.load()                  the start of the run, which must be in the file
     *     file.load({.index = 5})      a saved frame, counted from zero
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(load_options options = {}) const
    {
        return detail::load_state<R>(hdf5_reader<R>(path_), options.index);
    }

    /**
     * Load one complete state in other units, as in `file.load(units::si)`.
     *
     * This also converts the epoch and the softening. A file without physical units cannot be
     * converted and throws std::invalid_argument.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return detail::convert_state(load<R>(options), units);
    }

    /**
     * Save particles as the start of a run, at epoch zero and with the default gravity settings.
     *
     * The data goes to a temporary file that is renamed when it is complete. A failed write leaves
     * no partial file, and with `overwrite` the previous file stays as it was. This holds for
     * everything that write() can save.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, hdf5_options options = {}) const
    {
        write(nbody::initial_conditions<R>{.particles = bodies}, options);
    }

    /** Save particles together with their epoch and gravity settings. */
    template <math::floating_point R>
    void write(const nbody::initial_conditions<R> &state, hdf5_options options = {}) const
    {
        write(detail::state_history(state), options);
    }

    /** Save a complete trajectory with its run settings and diagnostics. */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, hdf5_options options = {}) const
    {
        detail::write_file(path_, history, options);
    }

    /**
     * Make sure that the file holds this run, and integrate only if it does not.
     *
     *     file.run(sim, {.duration = years(1'000), .sampling = {.save = every(days(10))}});
     *
     * - A missing file starts the run. The frames go straight to disk, so it can be larger than the
     *   memory. The run starts at the current state of `sim` and uses a copy, so `sim` stays there.
     * - A file with the same finished run is left alone, and nothing is integrated.
     * - A file with anything else throws std::invalid_argument, names the difference and stays as it is.
     * - With `overwrite`, the run always starts again and replaces the file once it is complete.
     *
     * The run is written to `name.partial.h5` first. If it fails after its first step, the frames so
     * far stay there. The next run() then throws until `overwrite` is set or that file is removed.
     *
     * The file always holds the complete start, so it can restart the run and be recognized later.
     * Sampling without velocities, without the initial frame or with only some of the particles
     * therefore throws before anything is integrated. For such files, use write(sim.run(...)).
     */
    template <math::floating_point R, class Solver>
    void run(const nbody::simulation<R, Solver> &sim, hdf5_run request) const
    {
        auto &[duration, sampling, compression, overwrite, flush_on_record] = request;
        const hdf5_options options{compression, overwrite, flush_on_record};
        const auto open = [](const std::filesystem::path &path) { return hdf5_reader<R>(path); };
        const auto create = [&](const std::filesystem::path &path, const auto &) {
            return std::make_unique<hdf5_writer<R>>(path, options);
        };
        detail::run_to_file(path_, sim, duration, std::move(sampling), overwrite, {}, open, create);
    }

    friend void print(const hdf5 &file, format fmt);
    friend void print(const hdf5 &file, frame_options options);
};

inline void print(const hdf5 &file, format fmt)
{
    detail::print_recording(hdf5_reader<>(file.path_), fmt);
}

inline void print(const hdf5 &file, frame_options options)
{
    const auto &[index, fmt] = options;
    detail::print_frame(hdf5_reader<>(file.path_), index, fmt);
}
} // namespace io
