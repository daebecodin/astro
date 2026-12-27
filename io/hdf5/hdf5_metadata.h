#pragma once

#include "core/simulation/recording/record_validation.h"
#include "hdf5_schema.h"
#include <concepts>
#include <cstdint>
#include <utility>

namespace io::detail
{
using HighFive::DataSet;
using HighFive::File;
using HighFive::Group;
using id_type = astro::particle::particle_id;

/** Store flags and counters with the same widths on every platform. */
struct write_fields
{
    Group group;
    template <typename T> void operator()(const char *key, const T &value)
    {
        if (group.hasAttribute(key))
        {
            group.getAttribute(key).write(value);
        }
        else
        {
            group.createAttribute(key, value);
        }
    }
    void operator()(const char *key, bool value)
    {
        (*this)(key, std::uint8_t(value));
    }
    void operator()(const char *key, std::size_t value)
    {
        operator()<std::uint64_t>(key, value);
    }
};

struct read_fields
{
    Group group;
    template <typename T> void operator()(const char *key, T &value) const
    {
        auto attr = group.getAttribute(key);
        if (!attr.getSpace().getDimensions().empty())
        {
            throw std::invalid_argument("Expected scalar HDF5 attribute");
        }
        if constexpr (std::same_as<T, bool> || std::same_as<T, std::size_t>)
        {
            const auto number = attr.read<std::uint64_t>();
            if constexpr (std::same_as<T, bool>)
            {
                if (number > 1)
                {
                    throw std::invalid_argument("Invalid recording flag");
                }
            }
            else if (!std::in_range<T>(number))
            {
                throw std::overflow_error("HDF5 count exceeds platform limits");
            }
            value = static_cast<T>(number);
        }
        else
        {
            value = attr.read<T>();
        }
    }
};

/** Each field name is shared by the reader and writer. */
inline void solver_fields(auto fields, auto &settings)
{
    auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
           initial, final, diagnostics] = settings;
    fields("name", name);
    fields("method", method);
    fields("initial_dt", dt);
    if (!adaptive)
    {
        return;
    }
    auto &[atol, rtol, min_dt, max_dt, max_retries, controller] = *adaptive;
    fields("atol", atol);
    fields("rtol", rtol);
    fields("min_dt", min_dt);
    fields("max_dt", max_dt);
    fields("max_retries", max_retries);
    fields("controller", controller);
}

inline void recording_fields(auto fields, auto &settings)
{
    auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
           initial, final, diagnostics] = settings;
    fields("system_size", size);
    fields("save_every", every);
    fields("initial", initial);
    fields("final", final);
    fields("velocities", velocities);
    if (interval)
    {
        fields("save_interval", *interval);
    }
}

inline void statistics(auto fields, auto &run)
{
    auto &[settings, start, end, counts, samples, interrupted] = run;
    auto &[accepted, rejected, evaluations] = counts;
    fields("start_time", start);
    fields("end_time", end);
    fields("samples", samples);
    fields("accepted", accepted);
    fields("rejected", rejected);
    fields("evaluations", evaluations);
    if (interrupted || fields.group.hasAttribute("interrupted"))
    {
        fields("interrupted", interrupted);
    }
}

/** Older schema 1 recordings used direct gravity and have neither attribute. */
inline void gravity_method(read_fields fields, auto &config)
{
    auto &[G, softening, solver, opening] = config;
    const bool method = fields.group.hasAttribute("solver");
    const bool angle = fields.group.hasAttribute("opening_angle");
    if (method != angle)
    {
        throw std::invalid_argument("Incomplete gravity settings");
    }
    if (!method)
    {
        return;
    }

    std::string name;
    fields("solver", name);
    fields("opening_angle", opening);
    if (name == "BarnesHut")
    {
        solver = astro::nbody::gravity_solver::barnes_hut;
    }
    else if (name != "Direct")
    {
        throw std::invalid_argument("Unknown gravity solver");
    }
}

inline void gravity_method(write_fields fields, const auto &config)
{
    auto &[G, softening, solver, opening] = config;
    const bool tree = solver == astro::nbody::gravity_solver::barnes_hut;
    fields("solver", std::string(tree ? "BarnesHut" : "Direct"));
    fields("opening_angle", opening);
}

/** All four reference attributes are optional as a group for legacy and numerical files. */
inline void reference_fields(write_fields fields, const std::optional<astro::nbody::physical_scales> &refs)
{
    if (!refs)
    {
        return;
    }
    (void)refs->system();
    const auto &[meters, gm, seconds, mode] = *refs;
    fields("meters", meters);
    fields("gm", gm);
    fields("seconds", seconds);
    fields("mode", std::uint8_t(mode == astro::unit_system_mode::normalized_physical));
}

inline void reference_fields(read_fields fields, std::optional<astro::nbody::physical_scales> &refs)
{
    unsigned count = 0;
    for (const char *key : {"meters", "gm", "seconds", "mode"})
    {
        count += fields.group.hasAttribute(key);
    }
    if (!count)
    {
        return;
    }
    if (count != 4)
    {
        throw std::invalid_argument("Incomplete physical references");
    }
    auto &scales = refs.emplace();
    auto &[meters, gm, seconds, mode] = scales;
    fields("meters", meters);
    fields("gm", gm);
    fields("seconds", seconds);
    bool normalized{};
    fields("mode", normalized);
    mode = normalized ? astro::unit_system_mode::normalized_physical : astro::unit_system_mode::physical;
}

inline void physical_fields(auto gravity, auto units, auto &settings)
{
    auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
           initial, final, diagnostics] = settings;
    auto &[length, mass, time] = labels;
    auto &[G, softening, solver, opening] = config;
    gravity("G", G);
    gravity("softening", softening);
    gravity_method(gravity, config);
    units("length", length);
    units("mass", mass);
    units("time", time);
    reference_fields(units, refs);
}

template <astro::math::floating_point real> void write_settings(File &file,
                                                                const astro::nbody::run_settings<real> &settings)
{
    auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
           initial, final, diagnostics] = settings;
    auto particles = file.getGroup(schema::particles);
    using body_type = astro::nbody::recorded_particle<real>;
    const auto column = [&]<typename T>(const char *name, T body_type::*member) {
        std::vector<T> values;
        values.reserve(bodies.size());
        for (const auto &body : bodies)
        {
            values.push_back(body.*member);
        }
        particles.createDataSet(name, values);
    };
    column("name", &body_type::name);
    column("mass", &body_type::mass);
    column("radius", &body_type::radius);
    solver_fields(write_fields{file.createGroup(schema::solver)}, settings);
    auto recording = file.createGroup(schema::recording);
    recording_fields(write_fields{recording}, settings);
    if (!schedule.empty())
    {
        recording.createDataSet(schema::save_times, schedule);
    }
    physical_fields(write_fields{file.createGroup(schema::gravity)}, write_fields{file.createGroup(schema::units)},
                    settings);
}

inline std::size_t vector_length(const DataSet &data)
{
    const auto dims = data.getDimensions();
    if (dims.size() != 1)
    {
        throw std::invalid_argument("Expected a one-dimensional HDF5 dataset");
    }
    return dims.front();
}

template <typename T> auto column(const Group &group, const char *key, std::size_t size)
{
    const auto data = group.getDataSet(key);
    if (vector_length(data) != size)
    {
        throw std::invalid_argument("Inconsistent particle column lengths");
    }
    return data.read<std::vector<T>>();
}

template <astro::math::floating_point real> auto read_settings(const File &file, std::span<const id_type> ids)
{
    auto settings = std::make_shared<astro::nbody::run_settings<real>>();
    auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
           initial, final, diagnostics] = *settings;
    const auto particles = file.getGroup(schema::particles);
    auto names = column<std::string>(particles, "name", ids.size());
    const auto masses = column<real>(particles, "mass", ids.size());
    const auto radii = column<real>(particles, "radius", ids.size());
    bodies.reserve(ids.size());
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        bodies.push_back({ids[i], std::move(names[i]), masses[i], radii[i]});
    }

    auto solver = file.getGroup(schema::solver);
    if (solver.hasAttribute("atol"))
    {
        adaptive.emplace();
    }
    solver_fields(read_fields{solver}, *settings);
    const auto recording = file.getGroup(schema::recording);
    if (recording.hasAttribute("save_interval"))
    {
        interval.emplace();
    }
    recording_fields(read_fields{recording}, *settings);
    if (recording.exist(schema::save_times))
    {
        auto data = recording.getDataSet(schema::save_times);
        if (!vector_length(data))
        {
            throw std::invalid_argument("Empty recording schedule");
        }
        schedule = data.read<std::vector<real>>();
    }
    physical_fields(read_fields{file.getGroup(schema::gravity)}, read_fields{file.getGroup(schema::units)}, *settings);
    astro::nbody::detail::check_settings(*settings);
    return settings;
}
} // namespace io::detail
