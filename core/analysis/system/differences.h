/** @file
 * Compare two recorded solutions on a common physical clock by stable particle ID.
 */
#pragma once

#include "core/range_views.h"
#include "core/settings.h"
#include "core/simulation/trajectory/trajectory.h"
#include "math/numeric/error.h"

namespace astro::analysis
{
/// Allow a small relative rounding error in the representation of the same epoch.
template <math::floating_point R> constexpr bool same_epoch(R first, R second) noexcept
{
    const R tolerance = numeric::relative_roundoff(first, second, settings::rounding::same_epoch);
    return std::abs(first - second) <= tolerance;
}

/** Per-epoch maxima of Euclidean differences in the common coordinate system. */
template <math::floating_point R> struct state_errors
{
    std::vector<R> position, velocity;
};

/// Match IDs once, then reduce each frame. Position-only sources omit the velocity result.
template <math::floating_point R>
state_errors<R> differences(const nbody::trajectory<R> &a, const nbody::trajectory<R> &b)
{
    const auto frames = a.frame_count();
    const auto ids = a.ids();
    if (frames != b.frame_count() || ids.size() != b.particle_count())
    {
        throw std::invalid_argument("Reference dimensions differ");
    }
    if (a.has_physical_units() != b.has_physical_units() || (a.has_physical_units() && a.units() != b.units()))
    {
        throw std::invalid_argument("Reference units differ");
    }
    std::vector<std::size_t> slots;
    slots.reserve(ids.size());
    for (const auto id : ids)
    {
        slots.push_back(nbody::detail::trajectory_access::slot_for(b, id));
    }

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
        if (!same_epoch(ta, tb))
        {
            throw std::invalid_argument("Reference sample times differ");
        }
        for (const auto &[j, slot] : astro::detail::enumerate(slots))
        {
            positions[i] = std::max(positions[i], math::error::absolute_error(pa.at(j), pb.at(slot)));
            if (va && vb)
            {
                velocities[i] = std::max(velocities[i], math::error::absolute_error(va->at(j), vb->at(slot)));
            }
        }
    }
    return result;
}
} // namespace astro::analysis
