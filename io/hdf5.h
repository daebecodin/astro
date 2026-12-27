/** @file
 * Read, write and stream trajectory files with internally managed HDF5 handles.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "hdf5/hdf5_reader.h"
#include "hdf5/hdf5_writer.h"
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

/// Stream the next simulation interval directly to an HDF5 file.
template <astro::math::floating_point R, class Solver>
void record(const std::filesystem::path &path, astro::nbody::simulation<R, Solver> &sim, astro::time_input duration,
            astro::nbody::record_options sampling = {}, hdf5_options options = {})
{
    const auto span = sim.system().time_value(duration);
    astro::ode::detail::target_time(sim.time(), span);
    astro::nbody::recorder<R> capture(std::move(sampling));
    hdf5_writer<R> file(path, options);
    sim.record(span, capture, file);
    file.close();
}
namespace detail
{
/// Write a single Cartesian state using the trajectory layout with no fictitious solve.
template <class R>
void write_state(const std::filesystem::path &path, const astro::particle::particle_batch<R> &bodies,
                 astro::time_input epoch, const astro::nbody::system_options<R> &gravity, hdf5_options options)
{
    const auto &[softening, solver, opening, shift] = gravity;
    if (shift)
    {
        auto centered = bodies;
        centered.shift_to_barycentric_frame();
        return write_state(path, centered, epoch, {softening, solver, opening}, options);
    }
    const auto scales = bodies.resolved_units();
    const auto time = astro::resolve<R>(epoch, scales);
    const auto settings = std::make_shared<const astro::nbody::run_settings<R>>(
        astro::nbody::run_settings<R>{.name = "Initial conditions",
                                      .method = "initial_conditions",
                                      .initial_dt = 0,
                                      .gravity = astro::nbody::detail::resolve_config(bodies, gravity),
                                      .units = astro::nbody::detail::recording_units(bodies.units(), {}),
                                      .references = astro::nbody::detail::recording_scales(scales),
                                      .system_size = bodies.size(),
                                      .particles = astro::nbody::detail::recorded_particles(bodies, bodies.ids()),
                                      .save_every = 1,
                                      .velocities = true,
                                      .initial = true,
                                      .final = true});
    hdf5_writer<R> file(path, options);
    file.initialize(bodies.ids(), true);
    file.append(time, bodies.initial_state());
    file.set_metadata({settings, time, time, {}, 1, false});
    file.close();
}

/// Recover static unit symbols only for matching physical scales and labels.
/// Custom scales retain neutral labels so no string view borrows file metadata.
inline astro::unit_system restart_units(const astro::nbody::physical_scales &refs,
                                        const astro::nbody::unit_labels &labels)
{
    const auto scales = refs.system();
    for (const auto &preset : {units::si, units::astronomical, units::galactic})
    {
        if (astro::nbody::detail::recording_scales(preset)->system() == scales &&
            astro::nbody::detail::recording_units(preset, {}) == labels)
        {
            return preset;
        }
    }
    return scales;
}
} // namespace detail

/// Save initial particles at epoch zero with the default gravity configuration.
template <class R>
void write(const std::filesystem::path &path, const astro::particle::particle_batch<R> &bodies,
           hdf5_options options = {})
{
    detail::write_state(path, bodies, 0, {}, options);
}

/// Save the full restart state, including epoch and gravitational configuration.
template <class R>
void write(const std::filesystem::path &path, const astro::nbody::initial_conditions<R> &state,
           hdf5_options options = {})
{
    const auto &[bodies, epoch, gravity] = state;
    detail::write_state(path, bodies, epoch, gravity, options);
}

/// Read only the selected frame. Omitting the index requires the original epoch.
template <astro::math::floating_point R = double>
[[nodiscard]] astro::nbody::initial_conditions<R> load(const std::filesystem::path &path,
                                                       std::optional<std::size_t> index = {})
{
    const hdf5_reader<R> file(path);
    const auto &metadata = file.metadata();
    if (!metadata || !file.frame_count() || !file.has_velocities())
    {
        throw std::invalid_argument("Restart needs metadata, positions and velocities");
    }
    const auto &[settings, start, end, counts, samples, interrupted] = *metadata;
    const auto &[name, method, dt, adaptive, gravity, units, refs, count, particles, every, interval, times, velocities,
                 initial, final, diagnostics] = *settings;
    const auto ids = file.ids();
    if (count != ids.size())
    {
        throw std::invalid_argument("Cannot restart a subset of the system");
    }
    const auto &[time, positions, speeds] = file.frame(index.value_or(0));
    if (!index)
    {
        detail::check_initial(file, time);
    }
    const auto &[G, softening, solver, opening] = gravity;
    const auto scales = refs ? detail::restart_units(*refs, units) : ::units::normalized(G);
    auto bodies = astro::particle::particle_batch<R>::restore(scales, ids, [&](std::size_t i) {
        const auto &[id, label, mass, radius] = particles.at(i);
        if (id != ids[i])
        {
            throw std::invalid_argument("Inconsistent particle order");
        }
        return astro::particle::particle<R>{label, mass, radius, positions.at(i), speeds->at(i)};
    });
    return {std::move(bodies), time, {softening, solver, opening}};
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
        if (exists())
        {
            using real = decltype(sim.time());
            return detail::reuse_recording(hdf5_reader<real>(path_), sim, target);
        }
        auto history = sim.run(duration, {.endpoint = astro::ode::endpoint_policy::exact});
        write(history);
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
