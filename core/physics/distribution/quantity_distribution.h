#pragma once

#include "core/units/angle/angle.h"
#include "math/statistics/distribution.h"
#include "core/units/quantity/quantity_concepts.h"
#include "core/units/quantity/quantity_factories.h"

namespace astro
{
    namespace detail
    {
        template<typename T>
        concept distribution_sample = scalar_ratio<std::remove_cvref_t<T>> ||
            (std::uniform_random_bit_generator<std::remove_reference_t<T>> &&
             std::is_lvalue_reference_v<T>);

        constexpr auto sample_value(scalar_ratio auto sample)
        {
            if constexpr (physical_quantity<decltype(sample)>)
                return sample.value();
            else
                return sample;
        }

        /** Keep the first unit and promote both bounds before sampling. */
        template<physical_quantity A, physical_quantity B, distribution_sample S, typename Draw>
            requires dimensions::same_dimension<A, B>
        constexpr auto draw_quantity(A a, B b, S&& sample, Draw draw)
        {
            using unit = typename A::unit_type;
            using common = std::common_type_t<typename A::value_type, typename B::value_type>;
            if constexpr (scalar_ratio<std::remove_cvref_t<S>>)
            {
                const auto u = sample_value(sample);
                using real = std::common_type_t<common, decltype(u)>;
                return quantity<unit, real>{draw(static_cast<real>(a.value()),
                    b.template convert<unit, real>().value(), static_cast<real>(u))};
            }
            else
                return quantity<unit, common>{draw(static_cast<common>(a.value()),
                    b.template convert<unit, common>().value(), sample)};
        }
    }

    template<length_quantity A, length_quantity B, detail::distribution_sample S>
    [[nodiscard]] constexpr auto annulus_radius(A lo, B hi, S&& sample)
    {
        return detail::draw_quantity(lo, hi, sample, [](auto a, auto b, auto&& u) {
            return math::stats::annulus_radius(a, b, u);
        });
    }

    template<length_quantity A, length_quantity B, detail::distribution_sample S>
    [[nodiscard]] constexpr auto power_law_radius(A lo, B hi, S&& sample)
    {
        return detail::draw_quantity(lo, hi, sample, [](auto a, auto b, auto&& u) {
            return math::stats::power_law_radius(a, b, u);
        });
    }

    template<physical_quantity A, physical_quantity B, detail::distribution_sample S>
        requires dimensions::same_dimension<A, B> && (!dimensions::is_dimensionless<A>)
    [[nodiscard]] constexpr auto gaussian(A mean, B sigma, S&& sample)
    {
        return detail::draw_quantity(mean, sigma, sample, [](auto a, auto b, auto&& u) {
            return math::stats::gaussian(a, b, u);
        });
    }

    [[nodiscard]] constexpr auto azimuth_angle(scalar_ratio auto sample)
    {
        const auto u = detail::sample_value(sample);
        using real = std::conditional_t<std::integral<decltype(u)>, double, std::remove_cv_t<decltype(u)>>;
        return radians(math::stats::azimuth(static_cast<real>(u)));
    }

    template<math::floating_point R = double, std::uniform_random_bit_generator Engine>
    [[nodiscard]] auto azimuth_angle(Engine& engine)
    {
        return radians(math::stats::azimuth<R>(engine));
    }

    template<length_quantity L, angle_unit A, math::floating_point R, length_quantity... Z>
        requires (sizeof...(Z) <= 1)
    [[nodiscard]] constexpr auto polar_to_cartesian(L radius, angle<A, R> theta, Z... height)
    {
        using unit = typename L::unit_type;
        using real = std::common_type_t<typename L::value_type, R, typename Z::value_type...>;
        return detail::make_quantity<unit>(math::stats::polar_to_cartesian(
            static_cast<real>(radius.value()), theta.template convert<angle_unit::radian, real>().value(),
            height.template convert<unit, real>().value()...));
    }

    template<length_quantity A, length_quantity B, std::uniform_random_bit_generator Engine>
    [[nodiscard]] auto sample_annulus_position(A lo, B hi, Engine& engine)
    {
        using unit = typename A::unit_type;
        using real = std::common_type_t<typename A::value_type, typename B::value_type>;
        return detail::make_quantity<unit>(math::stats::sample_annulus_position(
            static_cast<real>(lo.value()), hi.template convert<unit, real>().value(), engine));
    }

    template<length_quantity A, length_quantity B, length_quantity Z, std::uniform_random_bit_generator Engine>
    [[nodiscard]] auto sample_annulus_position(A lo, B hi, Z height, Engine& engine)
    {
        using unit = typename A::unit_type;
        using real = std::common_type_t<typename A::value_type, typename B::value_type, typename Z::value_type>;
        return detail::make_quantity<unit>(math::stats::sample_annulus_position(
            static_cast<real>(lo.value()), hi.template convert<unit, real>().value(),
            height.template convert<unit, real>().value(), engine));
    }
}
