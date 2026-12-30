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
 * One HDF5 file with a trajectory or a single state. Each call opens the file and closes it again.
 * Existing files are never replaced unless `overwrite` is set.
 *
 * Examples: https://daebecodin.github.io/astro/files/hdf5/
 */
class hdf5
{
    std::filesystem::path path_;

  public:
    /** Name the file. This does not touch the disk. */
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

    /** Load one complete state for make_sim(): the start of the run, or the saved frame `index`. */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(load_options options = {}) const
    {
        return detail::load_state<R>(hdf5_reader<R>(path_), options.index);
    }

    /**
     * Load one complete state in other units, together with its epoch and softening.
     * Throws std::invalid_argument if the file has no physical units.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(const astro::unit_system &units, load_options options = {}) const
    {
        return detail::convert_state(load<R>(options), units);
    }

    /**
     * Save particles as the start of a run, at epoch zero and with the default gravity settings.
     * A failed write leaves no partial file and keeps an existing one as it was.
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
     * Integrate a copy of `sim` into the file, unless the file already holds this run. Throws std::invalid_argument if
     * it holds anything else, or if the sampling leaves out the initial frame, velocities or some particles.
     * A run that fails after its first step stays in `name.partial.h5`.
     *
     * Details: https://daebecodin.github.io/astro/files/hdf5/#save-reuse-and-restart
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
