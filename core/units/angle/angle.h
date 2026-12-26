#pragma once

#include "math/numeric/angle_unit.h"
#include "core/units/quantity/quantity.h"

#include <compare>
#include <numbers>
#include <type_traits>

namespace astro
{
    /** An angle preserves its original unit and complete revolutions. */
    template<angle_unit Unit, math::floating_point Real = double>
    class angle
    {
        Real value_{};

    public:
        using value_type = Real;
        static constexpr auto unit = Unit;

        constexpr angle() = default;
        explicit constexpr angle(Real value) : value_(value) {}
        [[nodiscard]] constexpr Real value() const { return value_; }

        /** Convert via turns, \f$x_B=x_A T_B/T_A\f$. */
        template<angle_unit Target, math::floating_point R = Real>
        [[nodiscard]] constexpr auto convert() const
        {
            constexpr auto factor = detail::angle_factor<Unit, Target>;
            const auto scaled = value_ * factor;
            if (numeric::nonzero(value_) && numeric::zero(scaled))
                throw std::invalid_argument("Angle below representable precision");
            return angle<Target, R>{numeric::checked_cast<R>(scaled)};
        }

        [[nodiscard]] constexpr Real radians() const
        {
            return convert<angle_unit::radian>().value();
        }

        [[nodiscard]] constexpr angle operator+() const { return *this; }
        [[nodiscard]] constexpr angle operator-() const { return angle{-value_}; }

        /** Addition preserves the left unit. */
        template<angle_unit U, math::floating_point R>
        [[nodiscard]] constexpr auto operator+(angle<U, R> rhs) const
        {
            using common = std::common_type_t<Real, R>;
            return angle<Unit, common>{value_ + rhs.template convert<Unit, common>().value()};
        }

        template<angle_unit U, math::floating_point R>
        [[nodiscard]] constexpr auto operator-(angle<U, R> rhs) const
        {
            return *this + (-rhs);
        }

        template<math::arithmetic Scalar>
        [[nodiscard]] constexpr auto operator*(Scalar scale) const
        {
            return angle<Unit, std::common_type_t<Real, Scalar>>{value_ * scale};
        }

        template<math::arithmetic Scalar>
        [[nodiscard]] friend constexpr auto operator*(Scalar scale, angle x) { return x * scale; }

        template<math::arithmetic Scalar>
        [[nodiscard]] constexpr auto operator/(Scalar divisor) const
        {
            if (numeric::zero(divisor))
                throw std::domain_error("Cannot divide an angle by zero");
            return angle<Unit, std::common_type_t<Real, Scalar>>{value_ / divisor};
        }

        /** The ratio of angles is dimensionless. */
        template<angle_unit U, math::floating_point R>
        [[nodiscard]] constexpr auto operator/(angle<U, R> rhs) const
        {
            using common = std::common_type_t<Real, R>;
            const auto divisor = rhs.template convert<Unit, common>().value();
            return dimensionless<common>{value_} / divisor;
        }

        /** Compare in the coarser unit so both operand orders agree. */
        template<angle_unit U, math::floating_point R>
        [[nodiscard]] constexpr auto operator<=>(angle<U, R> rhs) const
        {
            using common = std::common_type_t<Real, R>;
            constexpr auto target = detail::full_turn<Unit, common> <= detail::full_turn<U, common>
                                  ? Unit : U;
            return convert<target, common>().value() <=> rhs.template convert<target, common>().value();
        }

        template<angle_unit U, math::floating_point R>
        [[nodiscard]] constexpr bool operator==(angle<U, R> rhs) const
        {
            return (*this <=> rhs) == 0;
        }
    };

    /** Orbital inputs accept raw radians or tagged angles. */
    template<math::floating_point Real>
    struct angle_input
    {
        Real radians{};

        constexpr angle_input() = default;
        constexpr angle_input(Real value) : radians(value) {}

        template<angle_unit U, math::floating_point R>
        constexpr angle_input(angle<U, R> value)
            : radians(value.template convert<angle_unit::radian, Real>().value()) {}

        explicit constexpr operator Real() const { return radians; }
    };

    namespace detail
    {
        template<angle_unit Unit, math::arithmetic T>
        [[nodiscard]] constexpr auto make_angle(T value)
        {
            using real = std::conditional_t<std::integral<T>, double, T>;
            return angle<Unit, real>{static_cast<real>(value)};
        }
    }

    template<math::arithmetic T>
    [[nodiscard]] constexpr auto radians(T x) { return detail::make_angle<angle_unit::radian>(x); }

    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto radians(angle<A, R> x)
    {
        return x.template convert<angle_unit::radian>();
    }

    template<math::arithmetic T>
    [[nodiscard]] constexpr auto degrees(T x) { return detail::make_angle<angle_unit::degree>(x); }

    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto degrees(angle<A, R> x)
    {
        return x.template convert<angle_unit::degree>();
    }

    template<math::arithmetic T>
    [[nodiscard]] constexpr auto arcminutes(T x) { return detail::make_angle<angle_unit::arcminute>(x); }

    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto arcminutes(angle<A, R> x)
    {
        return x.template convert<angle_unit::arcminute>();
    }

    template<math::arithmetic T>
    [[nodiscard]] constexpr auto arcseconds(T x) { return detail::make_angle<angle_unit::arcsecond>(x); }

    template<angle_unit A, math::floating_point R>
    [[nodiscard]] constexpr auto arcseconds(angle<A, R> x)
    {
        return x.template convert<angle_unit::arcsecond>();
    }
}
