/** @file
 * Save, reuse and restart simulations with HDF5 files.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "hdf5/hdf5_reader.h"
#include "hdf5/hdf5_writer.h"
#include "hdf5/initial_conditions.h"
#include "hdf5/recording.h"
#include "io/namespaces.h"
#include "reports/trajectory.h"

#include <cstddef>
#include <filesystem>
#include <optional>
#include <utility>

namespace io
{
class hdf5;

/** Summarize a saved run, like print(history). This reads only the settings and counters. */
void print(const hdf5 &file, format fmt = {});

/** Print one saved frame, counted from zero, like print(history, index). This reads only that frame. */
void print(const hdf5 &file, std::size_t index, format fmt = {});

/**
 * One HDF5 file, identified by its path.
 *
 *     const io::hdf5 file("binary.h5");
 *     const auto history = file.load_or_run(stars, fixed::leapfrog(days(1)), years(2));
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
     * Without an index this is the start of the run, which must be in the file. An index
     * selects a saved frame, counted from zero.
     */
    template <math::floating_point R = double>
    [[nodiscard]] nbody::initial_conditions<R> load(std::optional<std::size_t> index = {}) const
    {
        return detail::load_state<R>(path_, index);
    }

    /**
     * Save particles as the start of a run, at epoch zero and with the default gravity settings.
     *
     * A failed write leaves no partial file. With `overwrite`, the previous file is erased first, so
     * it can be lost in that case. This holds for everything that write() can save.
     */
    template <math::floating_point R>
    void write(const particle::particle_batch<R> &bodies, hdf5_options options = {}) const
    {
        detail::write_file(path_, bodies, options);
    }

    /** Save particles together with their epoch and gravity settings. */
    template <math::floating_point R>
    void write(const nbody::initial_conditions<R> &state, hdf5_options options = {}) const
    {
        detail::write_file(path_, state, options);
    }

    /** Save a complete trajectory with its run settings and diagnostics. */
    template <math::floating_point R> void write(const nbody::trajectory<R> &history, hdf5_options options = {}) const
    {
        detail::write_file(path_, history, options);
    }

    /**
     * Return the saved run if the file exists. Otherwise integrate once and save it.
     *
     * An existing file must match the system, the solver settings and the duration. If it does
     * not, this throws and leaves the file unchanged. A new run ends exactly at the requested
     * time and saves every accepted step. A failed run leaves no file behind.
     */
    template <class Source, class Solver>
    [[nodiscard]] auto load_or_run(Source &&source, nbody::method<Solver> method, astro::time_input duration) const
    {
        auto sim = nbody::make_sim(std::forward<Source>(source), method);
        const auto target = ode::detail::target_time(sim.time(), sim.system().time_value(duration));
        using real = decltype(sim.time());
        if (exists())
        {
            return detail::reuse_recording(hdf5_reader<real>(path_), sim, target);
        }
        detail::check_writable<real>(path_);
        auto history = sim.run(duration);
        detail::write_file(path_, history, {});
        return history;
    }

    /**
     * Advance a simulation and write its frames straight to disk, for runs too large for memory.
     *
     *     file.record(sim, years(1'000), {.save = every(days(10))});
     *
     * The simulation continues from its current time and ends exactly at the requested one. Set
     * `sampling.endpoint` to fixed_step_nearest to keep every step of a fixed solver equal.
     * Adaptive solvers accept only the exact endpoint.
     *
     * Invalid durations and endpoints throw before the file is opened. This matters with
     * `overwrite = true`, because opening the file erases its previous contents.
     */
    template <math::floating_point R, class Solver>
    void record(nbody::simulation<R, Solver> &sim, astro::time_input duration, nbody::run_options sampling = {},
                hdf5_options options = {}) const
    {
        ode::detail::target_time(sim.time(), sim.system().time_value(duration));
        const auto endpoint = std::exchange(sampling.endpoint, {}).value_or(ode::endpoint::exact);
        /* Validate the endpoint now. sim.record() would reject it only after the file was erased. */
        nbody::detail::resolve_endpoint<R, Solver>(endpoint);
        nbody::recorder<R> capture(std::move(sampling));
        hdf5_writer<R> file(path_, options);
        sim.record(duration, capture, file, endpoint);
        file.close();
    }

    friend void print(const hdf5 &file, format fmt);
    friend void print(const hdf5 &file, std::size_t index, format fmt);
};

inline void print(const hdf5 &file, format fmt)
{
    detail::print_recording(hdf5_reader<>(file.path_), fmt);
}

inline void print(const hdf5 &file, std::size_t index, format fmt)
{
    detail::print_frame(hdf5_reader<>(file.path_), index, fmt);
}
} // namespace io
