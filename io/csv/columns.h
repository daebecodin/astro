/** @file
 * Column names of the CSV files, with their units. "x [AU]" is the column x in astronomical units.
 */
#pragma once

#include "io/namespaces.h"
#include "math/numeric/numerical.h"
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
inline constexpr std::array trajectory_columns{time,        id,          name,        position[0], position[1],
                                               position[2], velocity[0], velocity[1], velocity[2]};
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

/** The units that the columns of a file can name. A unit without a known symbol stays empty. */
struct unit_symbols
{
    std::string_view length, mass, time;
    std::string velocity;
};

/** Find the symbols of a unit system. Plain numerical units have no physical scale, and so no symbols. */
[[nodiscard]] inline unit_symbols symbols_of(const astro::unit_system &units)
{
    if (!units.has_physical_scale())
    {
        return {};
    }
    const auto length = symbol_of(units.length, length_units);
    const auto time = symbol_of(units.time, time_units);
    const bool named = !length.empty() && !time.empty();
    return {length, symbol_of(units.mass, mass_units), time, named ? std::format("{}/{}", length, time) : ""};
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
    const auto [length, time] = split_ratio(unit);
    auto column = batch;
    column.length = find_unit(length, length_units);
    column.time = find_unit(time, time_units);
    return column.conversion_to(batch).velocity;
}

/**
 * Convert a time. The factor is exactly one between equal units, so those times stay unchanged.
 * unit_system converts lengths, masses and velocities, but has no conversion for times.
 */
[[nodiscard]] inline auto time_conversion(std::string_view unit, const astro::unit_system &batch)
{
    const auto factor = find_unit(unit, time_units).seconds / batch.time.seconds;
    return [factor](auto time) { return astro::numeric::checked_cast<decltype(time)>(time * factor); };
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
