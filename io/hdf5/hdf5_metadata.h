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

/**
 * Each field name is shared by the reader and writer.
 *
 * The accessors return references with the constness of `settings`. A writer passes const
 * settings and reads through them, while a reader passes mutable settings and fills them in.
 */
inline void solver_fields(auto fields, auto &settings)
{
    auto [name, method, dt, adaptive] = settings.solver();
    fields("name", name);
    fields("method", method);
    fields("initial_dt", dt);
    if (!adaptive)
    {
        return;
    }
    auto &[atol, rtol, min_dt, max_dt, max_retries, controller] = *adaptive;
    fields(schema::field::absolute_tolerance, atol);
    fields("rtol", rtol);
    fields("min_dt", min_dt);
    fields("max_dt", max_dt);
    fields("max_retries", max_retries);
    fields("controller", controller);
}

inline void recording_fields(auto fields, auto &settings)
{
    auto [every, interval, schedule] = settings.cadence();
    auto [velocities, initial, final] = settings.contents();
    fields("system_size", settings.system_size);
    fields("save_every", every);
    fields("initial", initial);
    fields("final", final);
    fields("velocities", velocities);
    if (interval)
    {
        fields(schema::field::save_interval, *interval);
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
    if (interrupted || fields.group.hasAttribute(schema::field::interrupted))
    {
        fields(schema::field::interrupted, interrupted);
    }
}

/** Older schema 1 recordings used direct gravity and have neither attribute. */
inline void gravity_method(read_fields fields, auto &config)
{
    auto &[G, softening, solver, opening] = config;
    const bool method = fields.group.hasAttribute(schema::field::gravity_solver);
    const bool angle = fields.group.hasAttribute(schema::field::opening_angle);
    if (method != angle)
    {
        throw std::invalid_argument("Incomplete gravity settings");
    }
    if (!method)
    {
        return;
    }

    std::string name;
    fields(schema::field::gravity_solver, name);
    fields(schema::field::opening_angle, opening);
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
    fields(schema::field::gravity_solver, std::string(tree ? "BarnesHut" : "Direct"));
    fields(schema::field::opening_angle, opening);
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
    fields(schema::field::meters, meters);
    fields(schema::field::gm, gm);
    fields(schema::field::seconds, seconds);
    fields(schema::field::mode, std::uint8_t(mode == astro::unit_system_mode::normalized_physical));
}

inline void reference_fields(read_fields fields, std::optional<astro::nbody::physical_scales> &refs)
{
    constexpr auto &keys = schema::field::references;
    std::size_t count = 0;
    for (const char *key : keys)
    {
        count += fields.group.hasAttribute(key);
    }
    if (!count)
    {
        return;
    }
    if (count != keys.size())
    {
        throw std::invalid_argument("Incomplete physical references");
    }
    auto &scales = refs.emplace();
    auto &[meters, gm, seconds, mode] = scales;
    fields(schema::field::meters, meters);
    fields(schema::field::gm, gm);
    fields(schema::field::seconds, seconds);
    bool normalized{};
    fields(schema::field::mode, normalized);
    mode = normalized ? astro::unit_system_mode::normalized_physical : astro::unit_system_mode::physical;
}

inline void physical_fields(auto gravity, auto units, auto &settings)
{
    auto [config, labels, refs, size, bodies] = settings.source();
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
    auto particles = file.getGroup(schema::particles);
    using body_type = astro::nbody::recorded_particle<real>;
    const auto column = [&]<typename T>(const char *name, T body_type::*member) {
        std::vector<T> values;
        values.reserve(settings.particles.size());
        for (const auto &body : settings.particles)
        {
            values.push_back(body.*member);
        }
        particles.createDataSet(name, values);
    };
    column(schema::field::name, &body_type::name);
    column(schema::field::mass, &body_type::mass);
    column(schema::field::radius, &body_type::radius);
    solver_fields(write_fields{file.createGroup(schema::solver)}, settings);
    auto recording = file.createGroup(schema::recording);
    recording_fields(write_fields{recording}, settings);
    if (!settings.save_times.empty())
    {
        recording.createDataSet(schema::save_times, settings.save_times);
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
    const auto particles = file.getGroup(schema::particles);
    auto names = column<std::string>(particles, schema::field::name, ids.size());
    const auto masses = column<real>(particles, schema::field::mass, ids.size());
    const auto radii = column<real>(particles, schema::field::radius, ids.size());
    auto &bodies = settings->particles;
    bodies.reserve(ids.size());
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        bodies.push_back({ids[i], std::move(names[i]), masses[i], radii[i]});
    }

    auto solver = file.getGroup(schema::solver);
    if (solver.hasAttribute(schema::field::absolute_tolerance))
    {
        settings->adaptive.emplace();
    }
    solver_fields(read_fields{solver}, *settings);
    const auto recording = file.getGroup(schema::recording);
    if (recording.hasAttribute(schema::field::save_interval))
    {
        settings->save_interval.emplace();
    }
    recording_fields(read_fields{recording}, *settings);
    if (recording.exist(schema::save_times))
    {
        auto data = recording.getDataSet(schema::save_times);
        if (!vector_length(data))
        {
            throw std::invalid_argument("Empty recording schedule");
        }
        settings->save_times = data.read<std::vector<real>>();
    }
    physical_fields(read_fields{file.getGroup(schema::gravity)}, read_fields{file.getGroup(schema::units)}, *settings);
    astro::nbody::detail::check_settings(*settings);
    return settings;
}
} // namespace io::detail
