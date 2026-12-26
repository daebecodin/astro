#pragma once

#include "physical_elements.h"
#include "quantity_orbit.h"
#include "kepler.h"

namespace astro
{
    namespace detail
    {
        /** Resolve roundoff using input precision. Scale the energy tolerance by μ/r. */
        constexpr orbit_type classify_conic(long double e, long double energy, long double potential,
                                            long double tolerance)
        {
            if (numeric::less_than_or_equal(e, tolerance))
                return orbit_type::circular;
            if (numeric::less_than_or_equal(numeric::absolute_value(energy), tolerance * potential))
                return orbit_type::parabolic;
            return numeric::positive(energy) ? orbit_type::hyperbolic : orbit_type::elliptic;
        }

        template<typename Q>
        inline constexpr long double input_epsilon = std::numeric_limits<typename Q::value_type>::epsilon();

        /** Classification needs no angles, period or reconstructed Cartesian state. */
        struct conic_data
        {
            orbit_type type;
            vec3<long double> r, h, e_vector;
            long double eccentricity, energy, mu;
        };

        template<position_vector P, velocity_vector V, gravity_source Source>
        constexpr conic_data orbital_invariants(const P& position, const V& velocity, const Source& source)
        {
            constexpr auto tolerance = 32 * std::max({input_epsilon<component_t<P>>,
                input_epsilon<component_t<V>>, input_epsilon<Source>});
            const auto r = spatial_coordinates(si_vector(position));
            const auto v = spatial_coordinates(si_vector(velocity));
            const auto mu = orbital_mu(source).value();
            const auto h = cross(r, v);
            positive_or_throw(magnitude(h));
            const auto e_vector = math::orbit::eccentricity_vector(r, v, mu);
            const auto e = math::orbit::detail::checked_eccentricity(e_vector);
            const auto energy = math::orbit::specific_orbital_energy(r, v, mu);
            if (!numeric::finite(energy))
                throw std::overflow_error("Nonfinite orbital energy");
            return {classify_conic(e, energy, mu / magnitude(r), tolerance), r, h, e_vector, e, energy, mu};
        }

        /** Wrap a numerical SI state, rejecting overflow in the final transformation. */
        constexpr auto physical_state(const std::pair<vec3<long double>, vec3<long double>>& state)
        {
            const auto& [r, v] = state;
            if (!numeric::finite(r) || !numeric::finite(v))
                throw std::overflow_error("Nonfinite Cartesian state");
            return std::pair{meters(r), meters_per_second(v)};
        }
    }

    /** Recover physical elements. Planar coordinates are embedded in the XY plane. */
    template<position_vector P, velocity_vector V, gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto cartesian_to_keplerian(const P& position, const V& velocity, const Source& source)
    {
        const auto [type, r, h, e_vector, e, energy, mu] = detail::orbital_invariants(position, velocity, source);
        math::orbit::orbital_elements<long double> raw{};
        raw.eccentricity = type == orbit_type::circular ? 0 : e;
        math::orbit::detail::set_angles(raw, normalize(h), r, e_vector);
        math::orbit::detail::set_orbit_size(raw, type == orbit_type::parabolic ? 0.L : energy, mu);
        const auto momentum = quantity<units::specific_angular_momentum_si, long double>{magnitude(h)};
        physical_orbital_elements<long double> result{
            .type = type,
            .semi_latus_rectum = semi_latus_rectum(momentum, meters_cubed_per_second_squared(mu)),
            .eccentricity = dimensionless<long double>{raw.eccentricity},
            .inclination = radians(raw.inclination),
            .longitude_of_ascending_node = radians(raw.longitude_of_ascending_node),
            .argument_of_periapsis = radians(raw.argument_of_periapsis),
            .true_anomaly = radians(raw.true_anomaly)};
        if (type != orbit_type::parabolic)
            result.semi_major_axis = meters(numeric::checked_cast<long double>(raw.semi_major_axis));
        if (raw.orbital_period)
            result.orbital_period = seconds(detail::positive_or_throw(*raw.orbital_period));
        return result;
    }

    template<position_vector P, velocity_vector V, gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr orbit_type classify_orbit(const P& r, const V& v, const Source& source)
    {
        return detail::orbital_invariants(r, v, source).type;
    }

    /** Reconstruct all four conic types using p, e and the supplied gravitational source. */
    template<math::floating_point R, gravity_source Source>
    [[nodiscard]] constexpr auto keplerian_to_cartesian(const physical_orbital_elements<R>& orbit,
                                                       const Source& source)
    {
        return detail::physical_state(detail::recovered_state(
            orbit, detail::si_value(orbit.semi_latus_rectum), detail::orbital_mu(source).value()));
    }

    /** Orbital input adapters resolve lengths and durations in SI. Untagged angles are radians. */
    template<math::floating_point R = double, gravity_source Source>
    [[nodiscard]] constexpr auto keplerian_to_cartesian(
        const math::orbit::orbital_input<R>& orbit, const Source& source)
    {
        const auto& [axis, e, inclination, node, periapsis, anomaly, period] = orbit;
        const auto mu = detail::orbital_mu(source).value();
        const auto a = detail::resolve_axis(axis.template resolve<long double>(units::si), period,
                                            mu, units::si, static_cast<long double>(std::numeric_limits<R>::epsilon()));
        return detail::physical_state(math::orbit::keplerian_to_cartesian<long double>(
            a, e, inclination.radians, node.radians, periapsis.radians, anomaly.radians, mu));
    }

    /** Propagate a relative two-body state by a signed physical time. Preserve planar shape. */
    template<position_vector P, velocity_vector V, gravity_source Source, time_quantity Time>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto propagate_kepler(const P& r, const V& v, const Source& source, const Time& dt)
    {
        const auto state = math::orbit::propagate_kepler(
            detail::spatial_coordinates(detail::si_vector(r)), detail::spatial_coordinates(detail::si_vector(v)),
            detail::orbital_mu(source).value(), detail::si_value(dt));
        if constexpr (detail::spatial<P>)
            return detail::physical_state(state);
        else
        {
            const auto& [position, velocity] = state;
            return std::pair{meters(position.x, position.y), meters_per_second(velocity.x, velocity.y)};
        }
    }
}
