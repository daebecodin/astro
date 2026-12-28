/** @file
 * Read scientific labels and scales from in-memory or persisted run metadata.
 * Labels alone never imply a physical conversion.
 */
#pragma once

#include "../detail/throw_if.h"
#include "core/simulation/recording/metadata.h"
#include "namespaces.h"
#include <tuple>

namespace plots::detail
{
/** Borrow just the display information needed by the trajectory and analysis adapters. */
inline auto recording_fields(const auto &source)
{
    throw_if(!source.metadata(), "Missing run metadata");
    const auto &settings = source.metadata()->settings;
    throw_if(!settings, "Missing run settings");
    const auto &[gravity, units, references, size, bodies] = settings->source();
    return std::tie(units, references, bodies);
}

/** Return owned labels so a temporary reader cannot leave dangling string views. */
inline auto labels(const auto &source)
{
    const auto [units, references, bodies] = recording_fields(source);
    return units;
}

/** Derive the velocity unit L / T, such as "km/s". It is empty if either symbol is missing. */
inline std::string velocity_unit(const nbody::unit_labels &labels)
{
    const auto &[length, mass, time] = labels;
    return length.empty() || time.empty() ? "" : length + "/" + time;
}

/** Derive energy units M L² / T² only when all base symbols are available. */
inline std::string energy_unit(const nbody::unit_labels &labels)
{
    const auto &[length, mass, time] = labels;
    if (mass.empty() || length.empty() || time.empty())
    {
        return {};
    }
    return mass + " " + length + "^2/" + time + "^2";
}
} // namespace plots::detail
