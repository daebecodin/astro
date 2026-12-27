#pragma once

#include "units/quantity/mass_conversion.h"
#include "units/quantity/quantity_vector_math.h"

#include <array>
#include <concepts>
#include <stdexcept>
#include <type_traits>

namespace astro
{
/** Combined parameter \f$\mu=\sum_i \mu_i\f$ for two or more sources. */
template <gravity_source... Sources>
    requires(sizeof...(Sources) >= 2)
[[nodiscard]] constexpr auto gravitational_parameter(const Sources &...sources)
{
    const std::array terms{gravitational_parameter(sources).value()...};
    try
    {
        const auto sum = numeric::compensated_sum<long double>(terms);
        return meters_cubed_per_second_squared(numeric::checked_cast<long double>(sum));
    }
    catch (const std::overflow_error &)
    {
        throw std::invalid_argument("Combined GM exceeds representable precision");
    }
}

/** Mass in the requested unit, \f$M_U=\mu/\mu_U\f$. For kilograms, \f$\mu_U=G\f$. */
template <const units::mass &Target = units::kilogram, gm_quantity GM>
    requires(units::physical_unit(Target))
[[nodiscard]] constexpr auto mass_from_gm(const GM &mu)
{
    const auto parameter = gravitational_parameter(mu).value();
    const auto mass = detail::checked_gravity_result(parameter, parameter / Target.gm);
    return quantity<units::unit<Target>, long double>{mass};
}
namespace detail
{
constexpr auto orbital_mu(const gravity_source auto &source)
{
    const auto mu = gravitational_parameter(source);
    positive_or_throw(mu.value());
    return mu;
}

constexpr auto orbital_distance(const length_quantity auto &r)
{
    return meters(positive_or_throw(si_value(r)));
}

constexpr auto physical_mass(const mass_quantity auto &m)
{
    check_gravity_source(m);
    return kilograms(si_value(m));
}
} // namespace detail

/** Point-source acceleration g = μ/r². Divide in stages to avoid squaring a large radius. */
template <unit_for<dimensions::acceleration> Out = units::meter_per_second_squared>
[[nodiscard]] constexpr auto gravitational_acceleration(const length_quantity auto &radius,
                                                        const gravity_source auto &source)
{
    const auto r = detail::orbital_distance(radius);
    return (detail::orbital_mu(source) / r / r).template convert<Out>();
}

/** Displacement points from source to target, so a = −g r̂. */
template <unit_for<dimensions::acceleration> Out = units::meter_per_second_squared>
[[nodiscard]] constexpr auto gravitational_acceleration(const position_vector auto &displacement,
                                                        const gravity_source auto &source)
{
    const auto r = meters(detail::si_vector(displacement));
    const auto length = magnitude(r);
    const auto g = gravitational_acceleration<Out>(length, source);
    return -(value(r) / length.value()) * g;
}

/** Specific potential Φ = −μ/r. */
template <unit_for<dimensions::specific_energy> Out = units::joule_per_kilogram>
[[nodiscard]] constexpr auto gravitational_potential(const length_quantity auto &radius,
                                                     const gravity_source auto &source)
{
    return (-detail::orbital_mu(source) / detail::orbital_distance(radius)).template convert<Out>();
}

/** Pair potential U = −μ₁m₂/r. A massless particle contributes zero energy. */
template <unit_for<dimensions::energy> Out = units::joule>
[[nodiscard]] constexpr auto gravitational_potential_energy(const gravity_source auto &source,
                                                            const mass_quantity auto &target,
                                                            const length_quantity auto &radius)
{
    return (-gravitational_parameter(source) / detail::orbital_distance(radius) * detail::physical_mass(target))
        .template convert<Out>();
}

template <unit_for<dimensions::energy> Out = units::joule>
[[nodiscard]] constexpr auto gravitational_potential_energy(const mass_quantity auto &target,
                                                            const gm_quantity auto &source,
                                                            const length_quantity auto &radius)
{
    return gravitational_potential_energy<Out>(source, target, radius);
}

/** Escape speed squared v² = 2μ/r. */
template <unit_for<dimensions::specific_energy> Out = units::joule_per_kilogram>
[[nodiscard]] constexpr auto escape_velocity_squared(const length_quantity auto &radius,
                                                     const gravity_source auto &source)
{
    return (-2 * gravitational_potential(radius, source)).template convert<Out>();
}

/** Escape speed v = √(2μ/r). */
template <unit_for<dimensions::velocity> Out = units::meter_per_second>
[[nodiscard]] constexpr auto escape_velocity(const length_quantity auto &radius, const gravity_source auto &source)
{
    return astro::sqrt(escape_velocity_squared(radius, source)).template convert<Out>();
}
} // namespace astro
