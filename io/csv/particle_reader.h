/** @file
 * Build a particle batch from a CSV file.
 */
#pragma once

#include "columns.h"
#include "core/particle/particle_batch.h"
#include "core/range_views.h"
#include "csv_reader.h"
#include "io/namespaces.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <filesystem>
#include <format>
#include <functional>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

namespace io::detail
{
/** A column of numbers, and the function that converts one of them to batch units. */
template <math::floating_point R> struct number_column
{
    std::size_t index{};
    std::function<R(R)> to_batch;
};

/** Where a file keeps each property of a particle. */
template <math::floating_point R> struct particle_columns
{
    std::optional<std::size_t> id;
    std::optional<std::size_t> name;
    number_column<R> mass;
    std::optional<number_column<R>> radius;
    std::array<number_column<R>, 3> position;
    std::array<number_column<R>, 3> velocity;
};

/** Refuse names that a file of particles does not have, and names that appear twice. */
inline void check_labels(const csv_reader &file)
{
    for (const auto &[i, label] : astro::detail::enumerate(file.labels()))
    {
        const auto name = column_name(label);
        if (!std::ranges::contains(csv_schema::particle_columns, name))
        {
            file.fail(std::format("Unknown column '{}'", label));
        }
        if (file.find(name) != i)
        {
            file.fail(std::format("Column '{}' appears twice", name));
        }
    }
}

/**
 * Read the unit of a column. Without one, its numbers already use batch units and stay unchanged.
 * `conversion(unit, batch)` is one of the conversions in columns.h.
 */
template <math::floating_point R>
[[nodiscard]] number_column<R> make_column(const csv_reader &file, std::size_t index, const astro::unit_system &batch,
                                           auto conversion)
{
    const auto to_batch = file.in_column(index, [&] {
        const auto unit = column_unit(file.labels()[index]);
        astro::throw_if(!unit.empty() && !batch.has_physical_scale(), "A unit needs a batch with physical units");
        return unit.empty() ? astro::coordinate_conversion{} : conversion(unit, batch);
    });
    return {index, to_batch};
}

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

/** Find every column in the first line. */
template <math::floating_point R>
[[nodiscard]] particle_columns<R> find_columns(const csv_reader &file, const astro::unit_system &batch)
{
    check_labels(file);
    const auto length = [&](std::size_t index) { return make_column<R>(file, index, batch, length_conversion); };
    const auto speed = [&](std::size_t index) { return make_column<R>(file, index, batch, velocity_conversion); };
    const auto axes = [&](const std::array<std::string_view, 3> &names, const auto &column) {
        const auto &[x, y, z] = names;
        return std::array{column(file.require(x)), column(file.require(y)), column(file.require(z))};
    };
    return {.id = file.find(csv_schema::id),
            .name = file.find(csv_schema::name),
            .mass = mass_column<R>(file, batch),
            .radius = file.find(csv_schema::radius).transform(length),
            .position = axes(csv_schema::position, length),
            .velocity = axes(csv_schema::velocity, speed)};
}

/** Read an ID and remember its line. A batch cannot hold the same ID twice. */
[[nodiscard]] inline particle::particle_id read_id(const csv_reader &file, std::size_t column,
                                                   std::unordered_map<std::size_t, std::size_t> &id_lines)
{
    return file.in_column(column, [&] {
        const auto id = parse_number<std::size_t>(file.text(column));
        const auto [known, is_new] = id_lines.try_emplace(id, file.line());
        if (!is_new)
        {
            throw std::invalid_argument(std::format("ID {} is already used in line {}", id, known->second));
        }
        return particle::particle_id{id};
    });
}

/** Read the particle in the current line. A missing name stays empty, and a missing radius is zero. */
template <math::floating_point R>
[[nodiscard]] particle::particle<R> read_particle(const csv_reader &file, const particle_columns<R> &columns)
{
    const auto number = [&](const number_column<R> &column) {
        return file.in_column(column.index, [&] { return column.to_batch(parse_number<R>(file.text(column.index))); });
    };
    const auto nonnegative = [&](const number_column<R> &column) {
        const auto value = number(column);
        file.in_column(column.index, [&] { astro::throw_if(value < 0, "The value must not be negative"); });
        return value;
    };
    const auto vector = [&](const std::array<number_column<R>, 3> &axes) {
        const auto &[x, y, z] = axes;
        return astro::vec3<R>{number(x), number(y), number(z)};
    };
    return {.name = columns.name ? std::string(file.text(*columns.name)) : "",
            .mass = nonnegative(columns.mass),
            .radius = columns.radius ? nonnegative(*columns.radius) : R{0},
            .position = vector(columns.position),
            .velocity = vector(columns.velocity)};
}

/** Load all particles of a file. The batch orders them by ID. */
template <math::floating_point R>
[[nodiscard]] particle::particle_batch<R> load_particles(const std::filesystem::path &path,
                                                         const astro::unit_system &batch)
{
    csv_reader file(path);
    const auto columns = find_columns<R>(file, batch);
    std::vector<particle::particle_id> ids;
    std::vector<particle::particle<R>> bodies;
    std::unordered_map<std::size_t, std::size_t> id_lines;
    while (file.next())
    {
        ids.push_back(columns.id ? read_id(file, *columns.id, id_lines) : particle::particle_id{ids.size()});
        bodies.push_back(read_particle(file, columns));
    }
    return particle::particle_batch<R>::restore(batch, ids, [&](std::size_t i) { return std::move(bodies[i]); });
}
} // namespace io::detail
