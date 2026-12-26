#pragma once

#include "quantity_factories.h"
#include "core/units/angle/angular_rate.h"

#include <ranges>
#include <utility>
#include <vector>

namespace astro
{
    /** Explicitly materialize a lazy range. Lvalue inputs are borrowed by transformations. */
    template<std::ranges::input_range Range>
    [[nodiscard]] auto collect(Range&& range)
    {
        std::vector<std::ranges::range_value_t<Range>> result;
        if constexpr (std::ranges::sized_range<Range>)
            result.reserve(std::ranges::size(range));
        for (auto&& element : range)
            result.emplace_back(element);
        return result;
    }

    namespace detail
    {
        template<typename R>
        concept convertible_range = std::ranges::input_range<R> &&
            (std::ranges::viewable_range<R> || std::is_lvalue_reference_v<R>);

        /** Borrow named move-only views, own temporary containers and compose temporary views. */
        template<convertible_range R, typename F>
        constexpr auto transform_range(R&& range, F convert)
        {
            if constexpr (std::ranges::viewable_range<R>)
                return std::views::transform(std::forward<R>(range), convert);
            else
                return std::views::transform(std::ranges::ref_view{range}, convert);
        }

        template<typename T>
        constexpr auto range_magnitude(const T& x)
        {
            if constexpr (physical_vector<T>)
                return astro::value(x);
            else
                return x.value();
        }

        template<typename T>
        constexpr auto si_magnitude(const T& x)
        {
            if constexpr (physical_vector<T>)
                return astro::si(x);
            else if constexpr (requires { x.radians(); })
                return x.radians();
            else
                return x.si();
        }

        template<typename R>
        concept measurement_range = detail::convertible_range<R> &&
            (physical_vector<std::ranges::range_value_t<R>> ||
             requires(std::ranges::range_reference_t<R> x) { x.value(); x.si(); } ||
             requires(std::ranges::range_reference_t<R> x) { x.value(); x.radians(); });
    }

    template<detail::measurement_range R>
    [[nodiscard]] constexpr auto value(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) {
            return detail::range_magnitude(x);
        });
    }

    template<detail::measurement_range R>
    [[nodiscard]] constexpr auto si(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) {
            return detail::si_magnitude(x);
        });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::seconds(x); }
    [[nodiscard]] constexpr auto seconds(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::seconds(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::minutes(x); }
    [[nodiscard]] constexpr auto minutes(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::minutes(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::hours(x); }
    [[nodiscard]] constexpr auto hours(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::hours(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::days(x); }
    [[nodiscard]] constexpr auto days(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::days(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::years(x); }
    [[nodiscard]] constexpr auto years(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::years(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::megayears(x); }
    [[nodiscard]] constexpr auto megayears(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::megayears(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::gigayears(x); }
    [[nodiscard]] constexpr auto gigayears(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::gigayears(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::meters(x); }
    [[nodiscard]] constexpr auto meters(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::meters(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilometers(x); }
    [[nodiscard]] constexpr auto kilometers(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilometers(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::au(x); }
    [[nodiscard]] constexpr auto au(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::au(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::parsecs(x); }
    [[nodiscard]] constexpr auto parsecs(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::parsecs(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kiloparsecs(x); }
    [[nodiscard]] constexpr auto kiloparsecs(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kiloparsecs(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::megaparsecs(x); }
    [[nodiscard]] constexpr auto megaparsecs(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::megaparsecs(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::light_years(x); }
    [[nodiscard]] constexpr auto light_years(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::light_years(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilograms(x); }
    [[nodiscard]] constexpr auto kilograms(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilograms(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::earth_masses(x); }
    [[nodiscard]] constexpr auto earth_masses(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::earth_masses(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::jupiter_masses(x); }
    [[nodiscard]] constexpr auto jupiter_masses(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::jupiter_masses(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::solar_masses(x); }
    [[nodiscard]] constexpr auto solar_masses(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::solar_masses(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::meters_per_second(x); }
    [[nodiscard]] constexpr auto meters_per_second(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::meters_per_second(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilometers_per_second(x); }
    [[nodiscard]] constexpr auto kilometers_per_second(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilometers_per_second(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::au_per_year(x); }
    [[nodiscard]] constexpr auto au_per_year(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::au_per_year(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::meters_per_second_squared(x); }
    [[nodiscard]] constexpr auto meters_per_second_squared(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::meters_per_second_squared(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilometers_per_second_squared(x); }
    [[nodiscard]] constexpr auto kilometers_per_second_squared(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilometers_per_second_squared(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::meters_cubed_per_second_squared(x); }
    [[nodiscard]] constexpr auto meters_cubed_per_second_squared(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::meters_cubed_per_second_squared(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilometers_cubed_per_second_squared(x); }
    [[nodiscard]] constexpr auto kilometers_cubed_per_second_squared(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilometers_cubed_per_second_squared(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::au_cubed_per_year_squared(x); }
    [[nodiscard]] constexpr auto au_cubed_per_year_squared(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::au_cubed_per_year_squared(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::joules_per_kilogram(x); }
    [[nodiscard]] constexpr auto joules_per_kilogram(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::joules_per_kilogram(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::joules(x); }
    [[nodiscard]] constexpr auto joules(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::joules(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::kilograms_per_cubic_meter(x); }
    [[nodiscard]] constexpr auto kilograms_per_cubic_meter(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::kilograms_per_cubic_meter(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::pascals(x); }
    [[nodiscard]] constexpr auto pascals(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::pascals(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::radians(x); }
    [[nodiscard]] constexpr auto radians(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::radians(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::degrees(x); }
    [[nodiscard]] constexpr auto degrees(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::degrees(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::arcminutes(x); }
    [[nodiscard]] constexpr auto arcminutes(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::arcminutes(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::arcseconds(x); }
    [[nodiscard]] constexpr auto arcseconds(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::arcseconds(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::radians_per_second(x); }
    [[nodiscard]] constexpr auto radians_per_second(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::radians_per_second(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::degrees_per_second(x); }
    [[nodiscard]] constexpr auto degrees_per_second(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::degrees_per_second(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::radians_per_day(x); }
    [[nodiscard]] constexpr auto radians_per_day(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::radians_per_day(x); });
    }

    template<detail::convertible_range R>
        requires requires(std::ranges::range_reference_t<R> x) { astro::degrees_per_day(x); }
    [[nodiscard]] constexpr auto degrees_per_day(R&& range)
    {
        return detail::transform_range(std::forward<R>(range), [](const auto& x) { return astro::degrees_per_day(x); });
    }
}
