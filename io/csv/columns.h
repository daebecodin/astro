/** @file
 * Column names of the CSV files, with their units. "x [AU]" is the column x in astronomical units.
 */
#pragma once

#include "io/namespaces.h"
#include "math/throw_if.h"
#include "units/system/unit_system.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

/** Names without their units. Changing one makes older files unreadable. */
namespace io::csv_schema
{
inline constexpr std::string_view time = "time";
inline constexpr std::string_view id = "id";
inline constexpr std::string_view name = "name";
inline constexpr std::string_view mass = "mass";
inline constexpr std::string_view gm = "gm"; /**< G times the mass. It can replace the mass. */
inline constexpr std::string_view radius = "radius";
inline constexpr std::array<std::string_view, 3> position{"x", "y", "z"};
inline constexpr std::array<std::string_view, 3> velocity{"vx", "vy", "vz"};

/** Every column that a file of particles can have. */
inline constexpr std::array particle_columns{
    id, name, mass, gm, radius, position[0], position[1], position[2], velocity[0], velocity[1], velocity[2]};

/** Every column that a trajectory can have. */
inline constexpr std::array trajectory_columns{
    time, id, name, mass, radius, position[0], position[1], position[2], velocity[0], velocity[1], velocity[2]};

/** Columns of the step data, next to `time`. */
inline constexpr std::string_view timestep = "timestep";
inline constexpr std::string_view evaluations = "evaluations";
inline constexpr std::string_view rejections = "rejections";
inline constexpr std::array diagnostic_columns{time, timestep, evaluations, rejections};

/* The files that can belong to a trajectory: `orbit.run.csv` and `orbit.diagnostics.csv`. */
inline constexpr std::string_view run_file = "run";
inline constexpr std::string_view diagnostics_file = "diagnostics";
} // namespace io::csv_schema

namespace io::detail
{
/* The units that a column can name, alone or in a ratio such as km/s. */
inline constexpr std::array length_units{units::meter,      units::kilometer,  units::au,        units::parsec,
                                         units::kiloparsec, units::megaparsec, units::light_year};
inline constexpr std::array mass_units{units::kilogram, units::earth_mass, units::jupiter_mass, units::solar_mass};
inline constexpr std::array time_units{units::second, units::minute,   units::hour,    units::day,
                                       units::year,   units::megayear, units::gigayear};

/** Remove the spaces around a text. */
[[nodiscard]] constexpr std::string_view trimmed(std::string_view text)
{
    const auto first = text.find_first_not_of(' ');
    if (first == std::string_view::npos)
    {
        return {};
    }
    return text.substr(first, text.find_last_not_of(' ') - first + 1);
}

/** The name in a column label: "x [AU]" gives "x". */
[[nodiscard]] constexpr std::string_view column_name(std::string_view label)
{
    return trimmed(label.substr(0, label.find('[')));
}

/** The unit in a column label: "x [AU]" gives "AU". A label without one gives an empty text. */
[[nodiscard]] constexpr std::string_view column_unit(std::string_view label)
{
    const auto bracket = label.find('[');
    if (bracket == std::string_view::npos)
    {
        return {};
    }
    astro::throw_if(!label.ends_with(']'), "The unit has no closing bracket");
    label.remove_suffix(1);
    return trimmed(label.substr(bracket + 1));
}

/** Join a name and a unit to a label. An empty unit gives the name alone. */
[[nodiscard]] inline std::string column_label(std::string_view name, std::string_view unit)
{
    return unit.empty() ? std::string(name) : std::format("{} [{}]", name, unit);
}

/** Find a unit by its symbol. If it is unknown, the message lists the ones to choose from. */
template <class Unit, std::size_t N>
[[nodiscard]] Unit find_unit(std::string_view symbol, const std::array<Unit, N> &known)
{
    const auto match = std::ranges::find(known, symbol, &Unit::symbol);
    if (match == known.end())
    {
        auto message = std::format("Unknown unit '{}'. Use one of:", symbol);
        for (const auto &unit : known)
        {
            message += std::format(" {}", unit.symbol);
        }
        throw std::invalid_argument(message);
    }
    return *match;
}

/** The symbol of the known unit with the same scale. Other scales give an empty text. */
template <class Unit, std::size_t N>
[[nodiscard]] constexpr std::string_view symbol_of(const Unit &unit, const std::array<Unit, N> &known)
{
    const auto match = std::ranges::find(known, unit.si_scale(), &Unit::si_scale);
    return match == known.end() ? std::string_view{} : match->symbol;
}

/** The symbols of the units that a file uses. An empty one is not written. */
struct unit_symbols
{
    std::string_view length, mass, time;
    std::string velocity;
};

/**
 * Find the symbols of a unit system. If the length or the time has none, all of them stay empty.
 *
 * A file names all of its units or none. With only some of them, nobody could tell what the other
 * numbers mean. The mass can still be empty, because a trajectory does not need it.
 */
[[nodiscard]] inline unit_symbols symbols_of(const astro::unit_system &units)
{
    /* Plain numerical units have no physical scale. Their scale of 1 would look like a meter. */
    if (!units.has_physical_scale())
    {
        return {};
    }
    const auto length = symbol_of(units.length, length_units);
    const auto time = symbol_of(units.time, time_units);
    if (length.empty() || time.empty())
    {
        return {};
    }
    return {length, symbol_of(units.mass, mass_units), time, std::format("{}/{}", length, time)};
}

/** Split a ratio such as "km/s" at its slash. */
[[nodiscard]] inline std::pair<std::string_view, std::string_view> split_ratio(std::string_view unit)
{
    const auto slash = unit.find('/');
    if (slash == std::string_view::npos)
    {
        throw std::invalid_argument(std::format("The unit '{}' is not a ratio such as km/s or km3/s2", unit));
    }
    return {trimmed(unit.substr(0, slash)), trimmed(unit.substr(slash + 1))};
}

/** The length and the time in a velocity unit such as "km/s". */
[[nodiscard]] inline std::pair<units::length, units::time> velocity_units(std::string_view unit)
{
    const auto [length, time] = split_ratio(unit);
    return {find_unit(length, length_units), find_unit(time, time_units)};
}

/* Spellings of a power. The caret comes first, because "^3" also ends with "3". */
inline constexpr std::array<std::string_view, 3> cubed{"^3", "³", "3"};
inline constexpr std::array<std::string_view, 3> squared{"^2", "²", "2"};

/** Remove a power from the end of a unit: "km3", "km^3" and "km³" all give "km". */
[[nodiscard]] inline std::string_view without_power(std::string_view unit,
                                                    const std::array<std::string_view, 3> &spellings)
{
    const auto spelling =
        std::ranges::find_if(spellings, [unit](std::string_view power) { return unit.ends_with(power); });
    if (spelling == spellings.end())
    {
        throw std::invalid_argument(std::format("'{}' lacks a power. Write the unit like km3/s2", unit));
    }
    return unit.substr(0, unit.size() - spelling->size());
}

/*
 * Conversions from the unit of a column to batch units. Each one describes the column as a unit system
 * that differs from the batch only in the units that the column names.
 */

[[nodiscard]] inline astro::coordinate_conversion length_conversion(std::string_view unit,
                                                                    const astro::unit_system &batch)
{
    auto column = batch;
    column.length = find_unit(unit, length_units);
    return column.conversion_to(batch).length;
}

/** Unit systems convert no plain times, but only the scale matters. So the time stands in for a length. */
[[nodiscard]] inline astro::coordinate_conversion time_conversion(std::string_view unit,
                                                                  const astro::unit_system &batch)
{
    const auto as_length = [](const units::time &time) {
        return astro::unit_system{.length = {time.seconds, time.symbol}};
    };
    return as_length(find_unit(unit, time_units)).conversion_to(as_length(batch.time)).length;
}

[[nodiscard]] inline astro::coordinate_conversion mass_conversion(std::string_view unit,
                                                                  const astro::unit_system &batch)
{
    auto column = batch;
    column.mass = find_unit(unit, mass_units);
    return column.conversion_to(batch).mass;
}

[[nodiscard]] inline astro::coordinate_conversion velocity_conversion(std::string_view unit,
                                                                      const astro::unit_system &batch)
{
    const auto [length, time] = velocity_units(unit);
    auto column = batch;
    column.length = length;
    column.time = time;
    return column.conversion_to(batch).velocity;
}

/**
 * Convert G times the mass to a mass.
 *
 * Mass units store their own GM in m³/s². One km³/s² is therefore a mass unit too, and G itself is
 * not needed. This matters because GM of the planets is known far better than G.
 */
[[nodiscard]] inline astro::coordinate_conversion gm_conversion(std::string_view unit, const astro::unit_system &batch)
{
    const auto [volume, time_squared] = split_ratio(unit);
    const auto length = find_unit(without_power(volume, cubed), length_units).meters;
    const auto time = find_unit(without_power(time_squared, squared), time_units).seconds;
    auto column = batch;
    column.mass = {length * length * length / (time * time), unit};
    return column.conversion_to(batch).mass;
}
} // namespace io::detail
