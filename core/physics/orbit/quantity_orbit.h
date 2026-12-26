#pragma once

#include "core/units/angle/angular_rate.h"
#include "core/physics/mechanics/quantity_mechanics.h"

namespace astro
{
    namespace detail
    {
        /** Preserve the input length unit unless the caller selected an output unit. */
        template<typename Out, length_quantity Length>
        constexpr auto length_result(const Length&, long double result)
        {
            return meters(result).template convert<output_unit<Out, typename Length::unit_type>>();
        }

        template<typename Out, velocity_vector V>
        using velocity_output = output_unit<Out, typename component_t<V>::unit_type>;

        template<angle_unit A, math::floating_point R>
        constexpr long double radians_value(angle<A, R> theta)
        {
            return theta.template convert<angle_unit::radian, long double>().value();
        }
    }

    /** Circular speed v = √(μ/r). */
    template<unit_for<dimensions::velocity> Out = units::meter_per_second>
    [[nodiscard]] constexpr auto circular_velocity(const length_quantity auto& r, const gravity_source auto& source)
    {
        return astro::sqrt(-gravitational_potential(r, source)).template convert<Out>();
    }

    /** Vis-viva v² = μ(2/r − 1/a). Hyperbolic axes are negative. */
    template<unit_for<dimensions::velocity> Out = units::meter_per_second>
    [[nodiscard]] constexpr auto vis_viva(const length_quantity auto& radius, const length_quantity auto& axis,
                                        const gravity_source auto& source)
    {
        const auto r = detail::orbital_distance(radius);
        const auto a = meters(detail::si_value(axis));
        return astro::sqrt(detail::orbital_mu(source) * (2 / r - 1 / a)).template convert<Out>();
    }

    /** Outward radial speed vᵣ = (r · v)/|r|. */
    template<detail::optional_unit<dimensions::velocity> Out = void, position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto radial_velocity(const P& r, const V& v)
    {
        const auto speed = math::orbit::radial_velocity(detail::si_vector(r), detail::si_vector(v));
        return meters_per_second(speed).template convert<detail::velocity_output<Out, V>>();
    }

    /** Radial component (v · r̂) r̂. */
    template<detail::optional_unit<dimensions::velocity> Out = void, position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto radial_velocity_vector(const P& r, const V& v)
    {
        return convert<detail::velocity_output<Out, V>>(
            project(meters_per_second(detail::si_vector(v)), meters(detail::si_vector(r))));
    }

    /** Tangential component v − vᵣ r̂. */
    template<detail::optional_unit<dimensions::velocity> Out = void, position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto tangential_velocity(const P& r, const V& v)
    {
        const auto radial = radial_velocity_vector<units::meter_per_second>(r, v);
        return convert<detail::velocity_output<Out, V>>(meters_per_second(detail::si_vector(v)) - radial);
    }

    /** Tangential speed |v − vᵣ r̂|. */
    template<detail::optional_unit<dimensions::velocity> Out = void, position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto tangential_speed(const P& r, const V& v)
    {
        return magnitude(tangential_velocity<Out>(r, v));
    }

    /** Eccentricity vector v × h / μ − r̂ in the input plane or space. */
    template<position_vector P, velocity_vector V, gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto eccentricity_vector(const P& r, const V& v, const Source& source)
    {
        const auto e = math::orbit::eccentricity_vector(
            detail::si_vector(r), detail::si_vector(v), detail::orbital_mu(source).value());
        if (!numeric::finite(e))
            throw std::overflow_error("Eccentricity exceeds representable precision");
        return e;
    }

    /** Scalar eccentricity e = |e⃗|. */
    template<position_vector P, velocity_vector V, gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto eccentricity(const P& r, const V& v, const Source& source)
    {
        return dimensionless<long double>{math::orbit::eccentricity(eccentricity_vector(r, v, source))};
    }

    /** Signed semi-major axis a = −μ/(2ε). */
    template<unit_for<dimensions::length> Out = units::meter_t>
    [[nodiscard]] constexpr auto semi_major_axis(const gravity_source auto& source,
                                                const specific_energy_quantity auto& energy)
    {
        return meters(math::orbit::semi_major_axis(detail::orbital_mu(source).value(),
                                                   detail::si_value(energy))).template convert<Out>();
    }

    template<unit_for<dimensions::length> Out = units::meter_t, position_vector P, velocity_vector V,
             gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto semi_major_axis(const P& r, const V& v, const Source& source)
    {
        const auto mu = detail::orbital_mu(source);
        return semi_major_axis<Out>(mu, specific_orbital_energy(r, v, mu));
    }

    /** Periapsis q = a(1 − e). */
    template<detail::optional_unit<dimensions::length> Out = void>
    [[nodiscard]] constexpr auto periapsis_distance(const length_quantity auto& a, scalar_ratio auto e)
    {
        return detail::length_result<Out>(a, math::orbit::periapsis_distance(detail::si_value(a), detail::ratio_value(e)));
    }

    /** Apoapsis Q = a(1 + e) for an ellipse. */
    template<detail::optional_unit<dimensions::length> Out = void>
    [[nodiscard]] constexpr auto apoapsis_distance(const length_quantity auto& a, scalar_ratio auto e)
    {
        return detail::length_result<Out>(a, math::orbit::apoapsis_distance(detail::si_value(a), detail::ratio_value(e)));
    }

    /** Semi-latus rectum p = a(1 − e²). */
    template<detail::optional_unit<dimensions::length> Out = void>
    [[nodiscard]] constexpr auto semi_latus_rectum(const length_quantity auto& a, scalar_ratio auto e)
    {
        return detail::length_result<Out>(a, math::orbit::semi_latus_rectum(detail::si_value(a), detail::ratio_value(e)));
    }

    /** p = |h|²/μ also applies to parabolas. */
    template<unit_for<dimensions::length> Out = units::meter_t,
             quantity_of<dimensions::specific_angular_momentum> H, gravity_source Source>
    [[nodiscard]] constexpr auto semi_latus_rectum(const H& h, const Source& source)
    {
        const auto momentum = h.template convert<units::specific_angular_momentum_si, long double>();
        const auto mu = detail::orbital_mu(source).value();
        const auto h_abs = detail::positive_or_throw(numeric::absolute_value(momentum.value()));
        return meters(detail::square_over(h_abs, mu)).template convert<Out>();
    }

    template<unit_for<dimensions::length> Out = units::meter_t, physical_vector H, gravity_source Source>
        requires dimensions::same_dimension<detail::component_t<H>, dimensions::specific_angular_momentum>
    [[nodiscard]] constexpr auto semi_latus_rectum(const H& h, const Source& source)
    {
        return semi_latus_rectum<Out>(magnitude(h), source);
    }

    /** Radius r = p/(1 + e cos ν). */
    template<detail::optional_unit<dimensions::length> Out = void, angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto orbital_radius(const length_quantity auto& p, scalar_ratio auto e, angle<A, R> nu)
    {
        const auto radius = math::orbit::orbital_radius(
            detail::si_value(p), detail::ratio_value(e), detail::radians_value(nu));
        return detail::length_result<Out>(p, radius);
    }

    /** Nearly circular Hill radius a ∛(μ_secondary / (3 μ_primary)). */
    template<detail::optional_unit<dimensions::length> Out = void>
    [[nodiscard]] constexpr auto hill_radius(const length_quantity auto& a, const gravity_source auto& secondary,
                                            const gravity_source auto& primary)
    {
        const auto radius = math::orbit::hill_radius(detail::si_value(a),
            gravitational_parameter(secondary).value(), detail::orbital_mu(primary).value());
        return detail::length_result<Out>(a, radius);
    }

    /** Bound period T = 2πa√(a/μ). */
    template<unit_for<dimensions::time> Out = units::second_t>
    [[nodiscard]] constexpr auto orbital_period(const length_quantity auto& axis, const gravity_source auto& source)
    {
        const auto period = math::orbit::orbital_period(detail::si_value(axis), detail::orbital_mu(source).value());
        return seconds(detail::positive_or_throw(period)).template convert<Out>();
    }

    /** Bound axis a = ∛(μ(T/2π)²). */
    template<unit_for<dimensions::length> Out = units::meter_t>
    [[nodiscard]] constexpr auto semi_major_axis_from_period(const time_quantity auto& period,
                                                           const gravity_source auto& source)
    {
        return meters(math::orbit::semi_major_axis_from_period(
            detail::si_value(period), detail::orbital_mu(source).value())).template convert<Out>();
    }

    /** Cycles per time f = 1/T. */
    template<unit_for<dimensions::frequency> Out = units::hertz>
    [[nodiscard]] constexpr auto orbital_frequency(const length_quantity auto& axis, const gravity_source auto& source)
    {
        return inverse(orbital_period(axis, source)).template convert<Out>();
    }

    /** Mean angular rate n = 2π/T. */
    [[nodiscard]] constexpr auto mean_motion(const length_quantity auto& axis, const gravity_source auto& source)
    {
        return angular_frequency(orbital_frequency(axis, source));
    }

    /** Elliptic mean anomaly M = E − e sin E. */
    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto kepler_equation(angle<A, R> E, scalar_ratio auto e)
    {
        return radians(math::orbit::kepler_equation(detail::radians_value(E), detail::ratio_value(e)));
    }

    /** Elliptic eccentric anomaly E from true anomaly ν. */
    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto eccentric_anomaly(angle<A, R> nu, scalar_ratio auto e)
    {
        return radians(math::orbit::eccentric_anomaly(detail::radians_value(nu), detail::ratio_value(e)));
    }

    /** Elliptic mean anomaly M from true anomaly ν. */
    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto mean_anomaly(angle<A, R> nu, scalar_ratio auto e)
    {
        return radians(math::orbit::mean_anomaly(detail::radians_value(nu), detail::ratio_value(e)));
    }
}
