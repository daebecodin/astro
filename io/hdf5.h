/** @file
 * Read, write and stream trajectory files with internally managed HDF5 handles.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "hdf5/hdf5_reader.h"
#include "hdf5/hdf5_writer.h"
#include "hdf5/initial_conditions.h"
#include "hdf5/recording.h"
#include "reports/trajectory.h"

namespace io
{
/// Restore an owning trajectory and available metadata from an HDF5 file.
template <astro::math::floating_point R = double> [[nodiscard]] auto read(const std::filesystem::path &path)
{
    return hdf5_reader<R>(path).read();
}

/// Persist a complete trajectory and close the HDF5 file before returning.
template <astro::math::floating_point R>
void write(const std::filesystem::path &path, const astro::nbody::trajectory<R> &history, hdf5_options options = {})
{
    hdf5_writer<R> file(path, options);
    file.write(history);
    file.close();
}

/**
 * Stream the next simulation interval directly to an HDF5 file.
 *
 * The simulation advances from its current time, and frames go to disk instead of memory. The
 * recording ends at the requested time by default, matching io::hdf5::record(), so the last
 * step of a fixed solver may be shorter. Pass fixed_step_nearest to keep every step equal.
 * Adaptive solvers accept only the exact policy.
 *
 * Invalid durations and policies throw before the file is opened. This matters with
 * overwrite = true, because opening the file erases its previous contents.
 */
template <astro::math::floating_point R, class Solver>
void record(const std::filesystem::path &path, astro::nbody::simulation<R, Solver> &sim, astro::time_input duration,
            astro::nbody::record_options sampling = {}, hdf5_options options = {},
            astro::ode::endpoint_policy endpoint = astro::ode::endpoint_policy::exact)
{
    const auto span = sim.system().time_value(duration);
    astro::ode::detail::target_time(sim.time(), span);
    /* Validate the policy now. sim.record() would reject it only after the file was erased. */
    astro::nbody::detail::resolve_endpoint<R, Solver>(endpoint);
    astro::nbody::recorder<R> capture(std::move(sampling));
    hdf5_writer<R> file(path, options);
    sim.record(span, capture, file, endpoint);
    file.close();
}

/// Inspect the first epoch without requiring a complete restartable state.
inline void initial(const std::filesystem::path &path, format fmt = {})
{
    const hdf5_reader<> file(path);
    if (!file.frame_count())
    {
        throw std::invalid_argument("No recorded frames");
    }
    detail::print_frame(file, 0, fmt, true);
}

/// Inspect a zero-based frame directly from disk.
inline void frame(const std::filesystem::path &path, std::size_t index, format fmt = {})
{
    detail::print_frame(hdf5_reader<>(path), index, fmt);
}

/** Own a path and open HDF5 handles only for the duration of each operation. */
class hdf5
{
    std::filesystem::path path_;

  public:
    /// Bind a filename without creating or opening it.
    explicit hdf5(std::filesystem::path path) : path_(std::move(path))
    {
    }

    /// Check the filesystem at the time of the call.
    [[nodiscard]] bool exists() const
    {
        return std::filesystem::exists(path_);
    }

    /// Restore the complete trajectory.
    template <astro::math::floating_point R = double> [[nodiscard]] auto read() const
    {
        return io::read<R>(path_);
    }

    /// Load the original state or a specific saved epoch.
    template <astro::math::floating_point R = double> [[nodiscard]] auto load(
        std::optional<std::size_t> index = {}) const
    {
        return io::load<R>(path_, index);
    }

    /// Write particles, initial conditions or a trajectory. Overwriting is opt-in.
    void write(const auto &data, hdf5_options options = {}) const
    {
        io::write(path_, data, options);
    }

    /// Print the verified initial frame.
    void initial(format fmt = {}) const
    {
        io::initial(path_, fmt);
    }

    /// Print a zero-based saved frame.
    void frame(std::size_t index, format fmt = {}) const
    {
        io::frame(path_, index, fmt);
    }

    /// Reuse a matching recording or integrate once and create a new file exclusively.
    template <class Source, class Solver>
    [[nodiscard]] auto record(Source &&source, astro::nbody::method<Solver> method, astro::time_input duration) const
    {
        auto sim = astro::nbody::make_sim(std::forward<Source>(source), method);
        const auto target = astro::ode::detail::target_time(sim.time(), sim.system().time_value(duration));
        using real = decltype(sim.time());
        if (exists())
        {
            return detail::reuse_recording(hdf5_reader<real>(path_), sim, target);
        }
        detail::check_writable<real>(path_);
        auto history = sim.run(duration, {.endpoint = astro::ode::endpoint_policy::exact});
        detail::write_new(path_, history);
        return history;
    }
};
} // namespace io

namespace astro
{
/// Start a fresh solver from the verified initial state without coupling the core to HDF5.
template <class Solver> auto make_sim(const ::io::hdf5 &file, nbody::method<Solver> method)
{
    using real = decltype(std::declval<const Solver &>().get_dt());
    return nbody::make_sim(file.load<real>(), method);
}
} // namespace astro
