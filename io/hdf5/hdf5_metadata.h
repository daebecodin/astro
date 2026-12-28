#pragma once

#include "core/simulation/recording/record_validation.h"
#include "hdf5_schema.h"
#include "io/namespaces.h"
#include "io/run_fields.h"
#include "math/throw_if.h"
#include <concepts>
#include <cstdint>
#include <ranges>
#include <utility>
#include <vector>

namespace io::detail
{
using HighFive::DataSet;
using HighFive::File;
using HighFive::Group;
using id_type = particle::particle_id;

/** Store flags and counters with the same widths on every platform. */
struct write_fields
{
    static constexpr bool reading = false;
    Group group;

    [[nodiscard]] bool contains(const char *key) const
    {
        return group.hasAttribute(key);
    }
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
    static constexpr bool reading = true;
    Group group;

    [[nodiscard]] bool contains(const char *key) const
    {
        return group.hasAttribute(key);
    }
    template <typename T> void operator()(const char *key, T &value) const
    {
        auto attr = group.getAttribute(key);
        astro::throw_if(!attr.getSpace().getDimensions().empty(), "Expected scalar HDF5 attribute");
        if constexpr (std::same_as<T, bool> || std::same_as<T, std::size_t>)
        {
            const auto number = attr.read<std::uint64_t>();
            if constexpr (std::same_as<T, bool>)
            {
                astro::throw_if(number > 1, "Invalid recording flag");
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

/** Store one column per particle property. Rows follow the order of particles/id. */
template <math::floating_point real>
void write_particles(Group particles, const std::vector<nbody::recorded_particle<real>> &bodies)
{
    using body_type = nbody::recorded_particle<real>;
    const auto column = [&]<typename T>(const char *name, T body_type::*member) {
        particles.createDataSet(name, bodies | std::views::transform(member) | std::ranges::to<std::vector<T>>());
    };
    column(field::name, &body_type::name);
    column(field::mass, &body_type::mass);
    column(field::radius, &body_type::radius);
}

template <math::floating_point real> void write_settings(File &file, const nbody::run_settings<real> &settings)
{
    write_particles(file.getGroup(schema::particles), settings.particles);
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
    astro::throw_if(dims.size() != 1, "Expected a one-dimensional HDF5 dataset");
    return dims.front();
}

template <typename T> auto column(const Group &group, const char *key, std::size_t size)
{
    const auto data = group.getDataSet(key);
    astro::throw_if(vector_length(data) != size, "Inconsistent particle column lengths");
    return data.read<std::vector<T>>();
}

/** Join the particle columns with their IDs. */
template <math::floating_point real> auto read_particles(const Group &particles, std::span<const id_type> ids)
{
    auto names = column<std::string>(particles, field::name, ids.size());
    const auto masses = column<real>(particles, field::mass, ids.size());
    const auto radii = column<real>(particles, field::radius, ids.size());
    std::vector<nbody::recorded_particle<real>> bodies;
    bodies.reserve(ids.size());
    for (auto &&[id, name, mass, radius] : std::views::zip(ids, names, masses, radii))
    {
        bodies.push_back({id, std::move(name), mass, radius});
    }
    return bodies;
}

template <math::floating_point real> auto read_settings(const File &file, std::span<const id_type> ids)
{
    auto settings = std::make_shared<nbody::run_settings<real>>();
    settings->particles = read_particles<real>(file.getGroup(schema::particles), ids);
    solver_fields(read_fields{file.getGroup(schema::solver)}, *settings);
    const auto recording = file.getGroup(schema::recording);
    recording_fields(read_fields{recording}, *settings);
    if (recording.exist(schema::save_times))
    {
        auto data = recording.getDataSet(schema::save_times);
        astro::throw_if(!vector_length(data), "Empty recording schedule");
        settings->save_times = data.read<std::vector<real>>();
    }
    physical_fields(read_fields{file.getGroup(schema::gravity)}, read_fields{file.getGroup(schema::units)}, *settings);
    nbody::detail::check_settings(*settings);
    return settings;
}
} // namespace io::detail
