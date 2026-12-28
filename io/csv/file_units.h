/** @file
 * Find out which units a CSV file uses, so that nobody has to repeat them when reading it.
 */
#pragma once

#include "columns.h"
#include "core/range_views.h"
#include "csv_reader.h"
#include "io/namespaces.h"
#include "units/system/unit_system.h"

#include <array>
#include <cstddef>
#include <format>
#include <optional>
#include <string_view>

namespace io::detail
{
/** The first column of numbers that names a unit, and the first one that does not. */
struct unit_usage
{
    std::optional<std::size_t> named, plain;
};

/** Check which columns name a unit. An ID and a name never have one. */
[[nodiscard]] inline unit_usage find_unit_usage(const csv_reader &file)
{
    unit_usage result;
    for (const auto &[i, label] : astro::detail::enumerate(file.labels()))
    {
        const auto name = column_name(label);
        if (name == csv_schema::id || name == csv_schema::name)
        {
            continue;
        }
        const auto unit = file.in_column(i, [&] { return column_unit(label); });
        auto &first = unit.empty() ? result.plain : result.named;
        if (!first)
        {
            first = i;
        }
    }
    return result;
}

/** Look up the unit that a column names. The file must have this column. */
template <class Unit, std::size_t N>
[[nodiscard]] Unit unit_of(const csv_reader &file, std::string_view name, const std::array<Unit, N> &known)
{
    const auto column = file.require(name);
    return file.in_column(column, [&] { return find_unit(column_unit(file.labels()[column]), known); });
}

/**
 * The units of a trajectory: those of `time` and `x`. The other columns are converted to them.
 *
 * Without any units, the numbers stay plain. In a file without masses, the mass unit is the kilogram.
 */
[[nodiscard]] inline astro::unit_system trajectory_units(const csv_reader &file)
{
    const auto [named, plain] = find_unit_usage(file);
    if (!named)
    {
        return units::normalized();
    }
    if (plain)
    {
        const auto &example = file.labels()[*named];
        file.fail(std::format("The column names no unit, but '{}' does. Name all units or none", example), *plain);
    }
    return {.length = unit_of(file, csv_schema::position[0], length_units),
            .mass = file.find(csv_schema::mass) ? unit_of(file, csv_schema::mass, mass_units) : units::kilogram,
            .time = unit_of(file, csv_schema::time, time_units)};
}

/**
 * The units of a file of particles: those of `mass` and `x`, and the time in `vx`.
 *
 * G depends on all three. If the file leaves one of them open, a guess could change the physics, so
 * the caller has to choose the units.
 */
[[nodiscard]] inline astro::unit_system particle_units(const csv_reader &file)
{
    const auto ask = [&](std::string_view problem, std::size_t column) {
        file.fail(std::format("{}. Choose the units, as in load(units::astronomical)", problem), column);
    };
    if (const auto plain = find_unit_usage(file).plain)
    {
        ask("The column names no unit", *plain);
    }
    const auto gm = file.find(csv_schema::gm);
    if (gm && !file.find(csv_schema::mass))
    {
        ask("A gm column leaves the mass unit open", *gm);
    }
    const auto mass = unit_of(file, csv_schema::mass, mass_units);
    const auto length = unit_of(file, csv_schema::position[0], length_units);
    const auto velocity = file.require(csv_schema::velocity[0]);
    const auto [velocity_length, time] =
        file.in_column(velocity, [&] { return velocity_units(column_unit(file.labels()[velocity])); });
    if (velocity_length != length)
    {
        const auto &position = file.labels()[file.require(csv_schema::position[0])];
        ask(std::format("The velocity uses another length than '{}'", position), velocity);
    }
    return {length, mass, time};
}
} // namespace io::detail
