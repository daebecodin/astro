#pragma once

#include "core/physics/gravity/quantity_gravity.h"
#include "core/physics/orbit/orbit.h"

namespace astro
{
    /** Kinetic energy K = m(v · v)/2. */
    template<unit_for<dimensions::energy> Out = units::joule>
    [[nodiscard]] constexpr auto kinetic_energy(const mass_quantity auto& mass, const velocity_vector auto& v)
    {
        const auto velocity = meters_per_second(detail::si_vector(v));
        return (detail::physical_mass(mass) * dot(velocity, velocity) / 2).template convert<Out>();
    }

    /** Linear momentum p = mv. */
    template<unit_for<dimensions::momentum> Out = units::linear_momentum_si>
    [[nodiscard]] constexpr auto linear_momentum(const mass_quantity auto& mass, const velocity_vector auto& v)
    {
        return convert<Out>(detail::physical_mass(mass) * meters_per_second(detail::si_vector(v)));
    }

    namespace detail
    {
        /** Planar cross products have one signed component. Spatial products have three. */
        template<units::unit_type Out, typename Product>
        constexpr auto momentum_result(const Product& product)
        {
            if constexpr (physical_vector<Product>)
                return convert<Out>(product);
            else
                return product.template convert<Out>();
        }
    }

    /** Specific angular momentum h = r × v. */
    template<unit_for<dimensions::specific_angular_momentum> Out = units::specific_angular_momentum_si,
             position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto specific_angular_momentum(const P& r, const V& v)
    {
        return detail::momentum_result<Out>(
            cross(meters(detail::si_vector(r)), meters_per_second(detail::si_vector(v))));
    }

    /** Angular momentum L = m h. */
    template<unit_for<dimensions::angular_momentum> Out = units::angular_momentum_si,
             mass_quantity Mass, position_vector P, velocity_vector V>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto angular_momentum(const Mass& mass, const P& r, const V& v)
    {
        return detail::momentum_result<Out>(detail::physical_mass(mass) * specific_angular_momentum(r, v));
    }

    /** Relative specific orbital energy ε = v²/2 − μ/r. */
    template<unit_for<dimensions::specific_energy> Out = units::joule_per_kilogram,
             position_vector P, velocity_vector V, gravity_source Source>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto specific_orbital_energy(const P& r, const V& v, const Source& source)
    {
        const auto energy = math::orbit::specific_orbital_energy(
            detail::si_vector(r), detail::si_vector(v), detail::orbital_mu(source).value());
        return joules_per_kilogram(energy).template convert<Out>();
    }

    /** Reduced mass m₁m₂/(m₁+m₂), evaluated without forming the product or sum of large masses. */
    template<unit_for<dimensions::mass> Out = units::kilogram_t>
    [[nodiscard]] constexpr auto reduced_mass(const mass_quantity auto& first, const mass_quantity auto& second)
    {
        const auto a = detail::physical_mass(first).value();
        const auto b = detail::physical_mass(second).value();
        const auto larger = detail::positive_or_throw(std::max(a, b));
        const auto smaller = std::min(a, b);
        return kilograms(smaller / (1 + smaller / larger)).template convert<Out>();
    }

    /** Two-body energy E = m_reduced ε in the center-of-mass frame. */
    template<unit_for<dimensions::energy> Out = units::joule, position_vector P, velocity_vector V,
             mass_quantity A, mass_quantity B>
        requires orbital_pair<P, V>
    [[nodiscard]] constexpr auto orbital_energy(const P& r, const V& v, const A& first, const B& second)
    {
        const auto mu = gravitational_parameter(first, second);
        return (reduced_mass(first, second) * specific_orbital_energy(r, v, mu)).template convert<Out>();
    }
}
