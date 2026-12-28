/** @file
 * Build a particle batch from a CSV file.
 */
#pragma once

#include "columns.h"
#include "core/particle/particle_batch.h"
#include "csv_reader.h"
#include "file_units.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include "number_columns.h"

#include <cstddef>
#include <filesystem>
#include <format>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace io::detail
{
/** Where a file keeps each property of a particle, and the units that the numbers get. */
template <math::floating_point R> struct particle_columns
{
    astro::unit_system units;
    std::optional<std::size_t> id;
    std::optional<std::size_t> name;
    number_column<R> mass;
    std::optional<number_column<R>> radius;
    axis_columns<R> position;
    axis_columns<R> velocity;
};

/** Masses come from a `mass` column, or from a `gm` column with G times the mass. */
template <math::floating_point R>
[[nodiscard]] number_column<R> mass_column(const csv_reader &file, const astro::unit_system &batch)
{
    const auto mass = file.find(csv_schema::mass);
    const auto gm = file.find(csv_schema::gm);
    if (mass.has_value() == gm.has_value())
    {
        file.fail("Expected either a 'mass' or a 'gm' column");
    }
    if (mass)
    {
        return make_column<R>(file, *mass, batch, mass_conversion);
    }
    auto result = make_column<R>(file, *gm, batch, gm_conversion);
    if (column_unit(file.labels()[*gm]).empty())
    {
        /* Plain numbers hold GM in batch units, so they still have to be divided by G. */
        result.to_batch = [batch](R value) { return batch.mass_from_gm<R>(value, false); };
    }
    return result;
}

/** Find every column in the first line. If `units` is empty, those of the file are used. */
template <math::floating_point R>
[[nodiscard]] particle_columns<R> find_particle_columns(const csv_reader &file,
                                                        const std::optional<astro::unit_system> &units)
{
    check_labels(file, csv_schema::particle_columns);
    const auto batch = units ? *units : particle_units(file);
    const auto length = [&](std::size_t index) { return make_column<R>(file, index, batch, length_conversion); };
    return {.units = batch,
            .id = file.find(csv_schema::id),
            .name = file.find(csv_schema::name),
            .mass = mass_column<R>(file, batch),
            .radius = file.find(csv_schema::radius).transform(length),
            .position = make_axes<R>(file, csv_schema::position, batch, length_conversion),
            .velocity = make_axes<R>(file, csv_schema::velocity, batch, velocity_conversion)};
}

/** Read the particle in the current line. A missing name stays empty, and a missing radius is zero. */
template <math::floating_point R>
[[nodiscard]] particle::particle<R> read_particle(const csv_reader &file, const particle_columns<R> &columns)
{
    const auto nonnegative = [&](const number_column<R> &column) {
        const auto value = read_number(file, column);
        file.in_column(column.index, [&] { astro::throw_if(value < 0, "The value must not be negative"); });
        return value;
    };
    return {.name = columns.name ? std::string(file.text(*columns.name)) : "",
            .mass = nonnegative(columns.mass),
            .radius = columns.radius ? nonnegative(*columns.radius) : R{0},
            .position = read_vector(file, columns.position),
            .velocity = read_vector(file, columns.velocity)};
}

/** Load all particles of a file. The batch orders them by ID. */
template <math::floating_point R>
[[nodiscard]] particle::particle_batch<R> load_particles(const std::filesystem::path &path,
                                                         const std::optional<astro::unit_system> &units)
{
    csv_reader file(path);
    const auto columns = find_particle_columns<R>(file, units);
    std::vector<particle::particle_id> ids;
    std::vector<particle::particle<R>> bodies;
    std::unordered_map<std::size_t, std::size_t> id_lines;
    while (file.next())
    {
        const auto id = columns.id ? read_id(file, *columns.id) : particle::particle_id{ids.size()};
        const auto [known, is_new] = id_lines.try_emplace(id.value, file.line());
        if (!is_new)
        {
            file.fail(std::format("ID {} is already used in line {}", id.value, known->second), columns.id);
        }
        ids.push_back(id);
        bodies.push_back(read_particle(file, columns));
    }
    const auto body_at = [&](std::size_t i) { return std::move(bodies[i]); };
    return particle::particle_batch<R>::restore(columns.units, ids, body_at);
}
} // namespace io::detail
