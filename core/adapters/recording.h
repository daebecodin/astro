/** @file
 * Read scientific labels and scales from in-memory or persisted run metadata.
 * Labels alone never imply a physical conversion.
 */
#pragma once

#include "plots/detail/throw_if.h"
#include "core/simulation/recording/metadata.h"
#include "namespaces.h"
#include <tuple>

namespace plots::detail
{
/** Borrow the recorded settings, which hold the display labels, physical scales and particles. */
inline const auto &recorded_settings(const auto &source)
{
    throw_if(!source.metadata(), "Missing run metadata");
    const auto &settings = source.metadata()->settings;
    throw_if(!settings, "Missing run settings");
    return *settings;
}

/** Return owned labels so a temporary reader cannot leave dangling string views. */
inline nbody::unit_labels labels(const auto &source)
{
    return recorded_settings(source).units;
}

/** Derive the velocity unit L / T, such as "km/s". It is empty if either symbol is missing. */
inline std::string velocity_unit(const nbody::unit_labels &labels)
{
    return labels.length.empty() || labels.time.empty() ? "" : labels.length + "/" + labels.time;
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
