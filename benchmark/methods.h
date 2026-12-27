/** @file
 * Define fixed-size integrator, step and tolerance sweeps with checked input domains.
 */
#pragma once

#include "core/ode/ode.h"
#include "units/quantity/quantity_input.h"
#include <array>
#include <optional>

namespace astro
{
    enum class integrator
    {
        euler, euler_cromer, leapfrog, rk4, adams_bashforth, whfast,
        rkf45, dopri54, rkf78, vern65, gr15
    };

    template<std::size_t N>
    struct integrators
    {
        std::array<integrator, N> values;

        /// Validate each solver identifier and retain the requested sweep order.
        constexpr explicit integrators(std::same_as<integrator> auto... ids) : values{ids...}
        {
            static_assert(N > 0 && sizeof...(ids) == N);
            for (auto id : values)
                if (id < integrator::euler || id > integrator::gr15)
                    throw std::invalid_argument("Unknown integrator");
        }
    };
    /// Infer the array length from the supplied entries.
    template<class... T> integrators(T...) -> integrators<sizeof...(T)>;

    template<std::size_t N>
    struct steps
    {
        std::array<time_input, N> values;

        /// Store positive finite initial steps without discarding their time scales.
        constexpr explicit steps(auto... dt) : values{time_input(dt)...}
        {
            static_assert(N > 0 && sizeof...(dt) == N);
            for (const auto& [value, physical] : values) ode::check_timestep(value);
        }
    };
    /// Infer the array length from the supplied entries.
    template<class... T> steps(T...) -> steps<sizeof...(T)>;

    /** A scalar sets relative tolerance and preserves the controller's absolute default. */
    struct tolerance
    {
        double rtol;
        std::optional<double> atol{};
    };

    template<std::size_t N>
    struct tolerances
    {
        std::array<tolerance, N> values;

        /// Validate relative and optional absolute tolerances for each adaptive setting.
        constexpr explicit tolerances(auto... args) : values{tolerance{args}...}
        {
            static_assert(sizeof...(args) == N);
            for (const auto& [relative, absolute] : values)
                math::error::check_tolerances(absolute.value_or(0), relative);
        }
    };
    /// Infer the array length from the supplied entries.
    template<class... T> tolerances(T...) -> tolerances<sizeof...(T)>;

    template<std::size_t I, std::size_t S, std::size_t T = 0>
    struct methods
    {
        integrators<I> solvers;
        steps<S> timesteps;
        tolerances<T> errors{};
    };
}
