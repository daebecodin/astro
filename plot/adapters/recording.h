/** @file
 * Read scientific labels and scales from in-memory or persisted run metadata.
 * Labels alone never imply a physical conversion.
 */
#pragma once

#include "core/simulation/recording/metadata.h"
#include <tuple>

namespace plots::detail
{
    /** Borrow just the display information needed by the trajectory and analysis adapters. */
    inline auto recording_fields(const auto& source)
    {
        if (!source.metadata()) throw std::invalid_argument("Missing run metadata");
        const auto& [settings, start, end, counts, samples, interrupted] = *source.metadata();
        if (!settings) throw std::invalid_argument("Missing run settings");
        const auto& [name, method, dt, adaptive, gravity, units, references, size, bodies,
                     cadence, interval, times, velocities, initial, final, diagnostics] = *settings;
        return std::tie(units, references, bodies);
    }

    /** Return owned labels so a temporary reader cannot leave dangling string views. */
    inline auto labels(const auto& source)
    {
        const auto [units, references, bodies] = recording_fields(source);
        return units;
    }

    /** Derive energy units M L² / T² only when all base symbols are available. */
    inline std::string energy_unit(const astro::nbody::unit_labels& labels)
    {
        const auto& [length, mass, time] = labels;
        if (mass.empty() || length.empty() || time.empty()) return {};
        return mass + " " + length + "^2/" + time + "^2";
    }
}
