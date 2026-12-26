#pragma once

#include "quantity_vector.h"

#include <type_traits>

namespace astro
{
    namespace detail
    {
        /** Integral input defaults to double so later division retains fractions. */
        template<units::unit_type U, math::arithmetic T>
        [[nodiscard]] constexpr auto make_quantity(T value)
        {
            using real = std::conditional_t<std::integral<T>, double, T>;
            return quantity<U, real>{static_cast<real>(value)};
        }

        /** Numbers acquire the requested unit. Quantities convert to it. */
        template<typename T, typename U>
        concept scalar_input = math::arithmetic<T> || quantity_of<T, U>;

        template<units::unit_type U, quantity_of<U> Q>
        [[nodiscard]] constexpr auto make_quantity(const Q& q)
        {
            return q.template convert<U>();
        }

        /** Accept a single compatible scalar or vector, or two or three raw coordinates. */
        template<typename U, typename T, typename... Rest>
        concept coordinate_input = (sizeof...(Rest) == 0 &&
            (scalar_input<T, U> || (vector<T> && scalar_input<component_t<T>, U>))) ||
            ((sizeof...(Rest) == 1 || sizeof...(Rest) == 2) &&
             math::arithmetic<T> && (math::arithmetic<Rest> && ...));

        template<units::unit_type U, vector V>
            requires scalar_input<component_t<V>, U>
        [[nodiscard]] constexpr auto make_quantity(const V& v)
        {
            if constexpr (physical_vector<V>)
                return astro::convert<U>(v);
            else
                return map_vector([](auto x) { return make_quantity<U>(x); }, v);
        }

        template<units::unit_type U, math::arithmetic... T>
            requires (sizeof...(T) == 2 || sizeof...(T) == 3)
        [[nodiscard]] constexpr auto make_quantity(T... components)
        {
            using common = std::common_type_t<T...>;
            if constexpr (sizeof...(T) == 2)
                return vec2{make_quantity<U>(static_cast<common>(components))...};
            else
                return vec3{make_quantity<U>(static_cast<common>(components))...};
        }
    }

    // Time in Julian years and subdivisions of a day

    template<detail::scalar_input<units::second_t> T>
    [[nodiscard]] constexpr auto seconds(T value)
    {
        return detail::make_quantity<units::second_t>(value);
    }

    template<detail::scalar_input<units::minute_t> T>
    [[nodiscard]] constexpr auto minutes(T value)
    {
        return detail::make_quantity<units::minute_t>(value);
    }

    template<detail::scalar_input<units::hour_t> T>
    [[nodiscard]] constexpr auto hours(T value)
    {
        return detail::make_quantity<units::hour_t>(value);
    }

    template<detail::scalar_input<units::day_t> T>
    [[nodiscard]] constexpr auto days(T value)
    {
        return detail::make_quantity<units::day_t>(value);
    }

    template<detail::scalar_input<units::year_t> T>
    [[nodiscard]] constexpr auto years(T value)
    {
        return detail::make_quantity<units::year_t>(value);
    }

    template<detail::scalar_input<units::megayear_t> T>
    [[nodiscard]] constexpr auto megayears(T value)
    {
        return detail::make_quantity<units::megayear_t>(value);
    }

    template<detail::scalar_input<units::gigayear_t> T>
    [[nodiscard]] constexpr auto gigayears(T value)
    {
        return detail::make_quantity<units::gigayear_t>(value);
    }

    // Length and mass

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::meter_t, T, Rest...>
    [[nodiscard]] constexpr auto meters(T first, Rest... rest)
    {
        return detail::make_quantity<units::meter_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::kilometer_t, T, Rest...>
    [[nodiscard]] constexpr auto kilometers(T first, Rest... rest)
    {
        return detail::make_quantity<units::kilometer_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::au_t, T, Rest...>
    [[nodiscard]] constexpr auto au(T first, Rest... rest)
    {
        return detail::make_quantity<units::au_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::parsec_t, T, Rest...>
    [[nodiscard]] constexpr auto parsecs(T first, Rest... rest)
    {
        return detail::make_quantity<units::parsec_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::kiloparsec_t, T, Rest...>
    [[nodiscard]] constexpr auto kiloparsecs(T first, Rest... rest)
    {
        return detail::make_quantity<units::kiloparsec_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::megaparsec_t, T, Rest...>
    [[nodiscard]] constexpr auto megaparsecs(T first, Rest... rest)
    {
        return detail::make_quantity<units::megaparsec_t>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::light_year_t, T, Rest...>
    [[nodiscard]] constexpr auto light_years(T first, Rest... rest)
    {
        return detail::make_quantity<units::light_year_t>(first, rest...);
    }

    template<detail::scalar_input<units::kilogram_t> T>
    [[nodiscard]] constexpr auto kilograms(T value)
    {
        return detail::make_quantity<units::kilogram_t>(value);
    }

    template<detail::scalar_input<units::earth_mass_t> T>
    [[nodiscard]] constexpr auto earth_masses(T value)
    {
        return detail::make_quantity<units::earth_mass_t>(value);
    }

    template<detail::scalar_input<units::jupiter_mass_t> T>
    [[nodiscard]] constexpr auto jupiter_masses(T value)
    {
        return detail::make_quantity<units::jupiter_mass_t>(value);
    }

    template<detail::scalar_input<units::solar_mass_t> T>
    [[nodiscard]] constexpr auto solar_masses(T value)
    {
        return detail::make_quantity<units::solar_mass_t>(value);
    }

    // Orbital velocity and acceleration

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::meter_per_second, T, Rest...>
    [[nodiscard]] constexpr auto meters_per_second(T first, Rest... rest)
    {
        return detail::make_quantity<units::meter_per_second>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::kilometer_per_second, T, Rest...>
    [[nodiscard]] constexpr auto kilometers_per_second(T first, Rest... rest)
    {
        return detail::make_quantity<units::kilometer_per_second>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::au_per_year, T, Rest...>
    [[nodiscard]] constexpr auto au_per_year(T first, Rest... rest)
    {
        return detail::make_quantity<units::au_per_year>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::meter_per_second_squared, T, Rest...>
    [[nodiscard]] constexpr auto meters_per_second_squared(T first, Rest... rest)
    {
        return detail::make_quantity<units::meter_per_second_squared>(first, rest...);
    }

    template<typename T, typename... Rest>
        requires detail::coordinate_input<units::kilometer_per_second_squared, T, Rest...>
    [[nodiscard]] constexpr auto kilometers_per_second_squared(T first, Rest... rest)
    {
        return detail::make_quantity<units::kilometer_per_second_squared>(first, rest...);
    }

    // Gravitational parameter

    template<detail::scalar_input<units::meter_cubed_per_second_squared> T>
    [[nodiscard]] constexpr auto meters_cubed_per_second_squared(T value)
    {
        return detail::make_quantity<units::meter_cubed_per_second_squared>(value);
    }

    template<detail::scalar_input<units::kilometer_cubed_per_second_squared> T>
    [[nodiscard]] constexpr auto kilometers_cubed_per_second_squared(T value)
    {
        return detail::make_quantity<units::kilometer_cubed_per_second_squared>(value);
    }

    template<detail::scalar_input<units::au_cubed_per_year_squared> T>
    [[nodiscard]] constexpr auto au_cubed_per_year_squared(T value)
    {
        return detail::make_quantity<units::au_cubed_per_year_squared>(value);
    }

    // Energy and SPH fluid quantities

    template<detail::scalar_input<units::joule_per_kilogram> T>
    [[nodiscard]] constexpr auto joules_per_kilogram(T value)
    {
        return detail::make_quantity<units::joule_per_kilogram>(value);
    }

    template<detail::scalar_input<units::joule> T>
    [[nodiscard]] constexpr auto joules(T value)
    {
        return detail::make_quantity<units::joule>(value);
    }

    template<detail::scalar_input<units::kilogram_per_cubic_meter> T>
    [[nodiscard]] constexpr auto kilograms_per_cubic_meter(T value)
    {
        return detail::make_quantity<units::kilogram_per_cubic_meter>(value);
    }

    template<detail::scalar_input<units::pascal> T>
    [[nodiscard]] constexpr auto pascals(T value)
    {
        return detail::make_quantity<units::pascal>(value);
    }
}
