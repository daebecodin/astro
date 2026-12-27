#pragma once

#include "core/settings.h"
#include "orbit.h"
#include "units/angle/angle.h"

namespace astro
{
enum class orbit_type
{
    circular,
    elliptic,
    parabolic,
    hyperbolic
};

/**
 * Recovered relative orbit in SI and radians. The semi-latus rectum sets the size for
 * reconstruction even when the semi-major axis is absent. Only bound states have a period.
 * The numerical orbit conventions apply for undefined node and periapsis angles.
 */
template <math::floating_point R = double> struct physical_orbital_elements
{
    using length = quantity<units::meter_t, R>;
    using time = quantity<units::second_t, R>;
    using angular = angle<angle_unit::radian, R>;

    orbit_type type{};
    std::optional<length> semi_major_axis{};
    length semi_latus_rectum{};
    dimensionless<R> eccentricity{};
    angular inclination{};
    angular longitude_of_ascending_node{};
    angular argument_of_periapsis{};
    angular true_anomaly{};
    std::optional<time> orbital_period{};
};

namespace detail
{
/** A recovered bound orbit carries both values. Keep its axis if they agree. */
template <math::floating_point real, typename Period>
constexpr real resolve_axis(real axis, const std::optional<Period> &period, real mu, const unit_system &scales,
                            real epsilon = std::numeric_limits<real>::epsilon())
{
    if (!period)
    {
        return axis;
    }

    const auto time = astro::resolve<real>(*period, scales);
    const auto derived = math::orbit::semi_major_axis_from_period(time, mu);
    if (numeric::zero(axis))
    {
        return derived;
    }

    const auto tolerance = settings::rounding::orbit_size * epsilon * derived;
    if (!numeric::less_than_or_equal(std::abs(axis - derived), tolerance))
    {
        throw std::invalid_argument("Semi-major axis and orbital period disagree");
    }
    return axis;
}

/** Rebuild from p and orientation using the destination frame's μ and length unit. */
template <math::floating_point R, math::floating_point T>
constexpr auto recovered_state(const physical_orbital_elements<T> &orbit, R p, R mu)
{
    return math::orbit::cartesian_from_latus_rectum(p, numeric::checked_cast<R>(orbit.eccentricity.value()),
                                                    numeric::checked_cast<R>(orbit.inclination.value()),
                                                    numeric::checked_cast<R>(orbit.longitude_of_ascending_node.value()),
                                                    numeric::checked_cast<R>(orbit.argument_of_periapsis.value()),
                                                    numeric::checked_cast<R>(orbit.true_anomaly.value()), mu);
}
} // namespace detail
} // namespace astro
