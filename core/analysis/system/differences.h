/** @file
 * Compare two recorded solutions on a common physical clock by stable particle ID.
 */
#pragma once

#include "core/range_views.h"
#include "core/settings.h"
#include "core/simulation/trajectory/trajectory.h"
#include "math/numeric/error.h"
#include "math/throw_if.h"

#include <cmath>
#include <ranges>
#include <vector>

namespace astro::analysis
{
/// Allow a small relative rounding error in the representation of the same epoch.
template <math::floating_point R> constexpr bool same_epoch(R first, R second) noexcept
{
    const R tolerance = numeric::relative_roundoff(first, second, settings::rounding::same_epoch);
    return std::abs(first - second) <= tolerance;
}

/**
 * Check that two recordings store their numbers in the same units.
 *
 * Recordings with physical scales match when their length, mass and time scales and their unit
 * system mode are equal. Two recordings without physical scales also match, because both hold plain
 * numbers. A recording with scales never matches one without.
 *
 * This ignores display labels. Different scales can share a label such as "L0".
 */
template <math::floating_point R>
[[nodiscard]] bool same_units(const nbody::trajectory<R> &first, const nbody::trajectory<R> &second)
{
    const bool physical = first.has_physical_units();
    if (physical != second.has_physical_units())
    {
        return false;
    }
    return !physical || first.units() == second.units();
}

namespace detail
{
/**
 * Check that two recordings measure times, positions and velocities in the same units.
 *
 * Unlike same_units(), this ignores the mass unit and the unit system mode. Both only matter for
 * masses and gravity. A trajectory from a CSV file has no masses, so its mass unit says nothing.
 */
template <math::floating_point R>
[[nodiscard]] bool same_length_and_time(const nbody::trajectory<R> &first, const nbody::trajectory<R> &second)
{
    if (!first.has_physical_units() || !second.has_physical_units())
    {
        return same_units(first, second);
    }
    const auto a = first.units();
    const auto b = second.units();
    return a.length == b.length && a.time == b.time;
}

/**
 * Return the larger of two errors, or NaN if either one is NaN.
 *
 * std::max(0, NaN) returns 0, because every comparison with NaN is false. A broken recording
 * would then look like a perfect match.
 */
template <math::floating_point R> [[nodiscard]] constexpr R larger_error(R largest, R next) noexcept
{
    return next > largest || std::isnan(next) ? next : largest;
}
} // namespace detail

/**
 * Per-epoch maxima of Euclidean differences in the common coordinate system.
 * An epoch with a NaN coordinate in either recording has a NaN maximum.
 */
template <math::floating_point R> struct state_errors
{
    std::vector<R> position, velocity;
};

/**
 * Match IDs once, then reduce each frame. Position-only sources omit the velocity result.
 * Both recordings need the same length and time units, but their mass units may differ.
 */
template <math::floating_point R>
state_errors<R> differences(const nbody::trajectory<R> &a, const nbody::trajectory<R> &b)
{
    const auto frames = a.frame_count();
    const auto ids = a.ids();
    throw_if(frames != b.frame_count() || ids.size() != b.particle_count(), "Reference dimensions differ");
    throw_if(!detail::same_length_and_time(a, b), "Reference units differ");
    const auto slot_in_b = [&b](auto id) { return nbody::detail::trajectory_access::slot_for(b, id); };
    const auto slots = ids | std::views::transform(slot_in_b) | std::ranges::to<std::vector>();

    state_errors<R> result;
    auto &[positions, velocities] = result;
    positions.resize(frames);
    if (a.has_velocities() && b.has_velocities())
    {
        velocities.resize(frames);
    }
    for (std::size_t i = 0; i < frames; ++i)
    {
        const auto &[ta, pa, va] = a.frame(i);
        const auto &[tb, pb, vb] = b.frame(i);
        throw_if(!same_epoch(ta, tb), "Reference sample times differ");
        for (const auto &[j, slot] : astro::detail::enumerate(slots))
        {
            positions[i] = detail::larger_error(positions[i], math::error::absolute_error(pa.at(j), pb.at(slot)));
            if (va && vb)
            {
                const auto error = math::error::absolute_error(va->at(j), vb->at(slot));
                velocities[i] = detail::larger_error(velocities[i], error);
            }
        }
    }
    return result;
}
} // namespace astro::analysis
