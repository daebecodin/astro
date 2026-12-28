/** @file
 * Bind a fixed or adaptive integrator to a simulation's time scale.
 */
#pragma once

#include "core/ode/ode.h"
#include "units/quantity/quantity_input.h"
#include <optional>

namespace astro
{
/** Error tolerances are numerical. Step bounds use the same units as the initial step. */
struct adaptive_options
{
    std::optional<double> rtol{}, atol{};
    std::optional<time_input> min_dt{}, max_dt{};
    std::optional<std::size_t> max_retries{};
};

/**
 * Every setting of a fixed method by name, as in `fixed::leapfrog({.dt = days(1)})`.
 * The step has no default, because a good one depends on the system. Without it the call does not compile.
 */
struct fixed_setup
{
    time_input dt;
};

/** Every setting of an adaptive method by name. Only the first step `dt` is required. */
struct adaptive_setup
{
    time_input dt;
    std::optional<double> rtol{}, atol{};
    std::optional<time_input> min_dt{}, max_dt{};
    std::optional<std::size_t> max_retries{};
};

namespace nbody
{
/** A reusable method specification has no evolving solution or controller state. */
template <class Solver> class method
{
    static constexpr bool adaptive = requires(Solver &s) { s.set_tolerances(0., 0.); };
    struct empty
    {
    };
    time_input step_;
    [[no_unique_address]] std::conditional_t<adaptive, adaptive_options, empty> options_{};

  public:
    using solver_type = Solver;

    /// Retain the input units until the initial system is known.
    constexpr explicit method(time_input step) : step_(step)
    {
    }

    /// Only adaptive integrators accept error controls.
    constexpr method(time_input step, adaptive_options options)
        requires adaptive
        : step_(step), options_(options)
    {
    }

    /// Name the step, as in `fixed::rk4({.dt = days(1)})`.
    constexpr explicit method(fixed_setup setup)
        requires(!adaptive)
        : method(setup.dt)
    {
    }

    /// Name the first step and any error controls, as in `adaptive::gr15({.dt = days(1), .rtol = 1e-10})`.
    constexpr explicit method(adaptive_setup setup)
        requires adaptive
        : method(setup.dt, {setup.rtol, setup.atol, setup.min_dt, setup.max_dt, setup.max_retries})
    {
    }

    /// Construct a fresh numerical solver, resolving physical times exactly once.
    template <math::floating_point R> Solver bind(const unit_system &units) const
    {
        Solver solver(astro::resolve<R>(step_, units));
        if constexpr (adaptive)
        {
            /* Convert only the options that were set. An empty option keeps the solver's own default. */
            const auto &[relative, absolute, minimum, maximum, retries] = options_;
            if (absolute || relative)
            {
                constexpr auto narrow = numeric::checked_cast<R, double>;
                solver.set_tolerances(absolute.transform(narrow).value_or(solver.get_atol()),
                                      relative.transform(narrow).value_or(solver.get_rtol()));
            }
            if (minimum || maximum)
            {
                const auto resolved = [&](const time_input &dt) { return astro::resolve<R>(dt, units); };
                solver.set_dt_bounds(minimum.transform(resolved).value_or(solver.get_dt_min()),
                                     maximum.transform(resolved).value_or(solver.get_dt_max()));
            }
            if (retries)
            {
                solver.set_max_retries(*retries);
            }
        }
        return solver;
    }
};

/// Accept both a public method specification and a low-level ODE type in template APIs.
template <class S> struct numerical_solver
{
    using type = S;
};
template <class S> struct numerical_solver<method<S>>
{
    using type = S;
};
template <class S> using solver_for = typename numerical_solver<S>::type;
} // namespace nbody

/** Application-level fixed methods accept typed or numerical time steps. */
struct fixed
{
    using euler = nbody::method<ode::fixed<>::euler>;
    using euler_cromer = nbody::method<ode::fixed<>::euler_cromer>;
    using leapfrog = nbody::method<ode::fixed<>::leapfrog>;
    using rk4 = nbody::method<ode::fixed<>::rk4>;
    using adams_bashforth = nbody::method<ode::fixed<>::adams_bashforth>;
    using whfast = nbody::method<ode::fixed<>::whfast>;
};

/** Application-level adaptive methods share named tolerance and timestep settings. */
struct adaptive
{
    using rkf45 = nbody::method<ode::adaptive<>::rkf45>;
    using dopri54 = nbody::method<ode::adaptive<>::dopri54>;
    using rkf78 = nbody::method<ode::adaptive<>::rkf78>;
    using vern65 = nbody::method<ode::adaptive<>::vern65>;
    using vern98 = nbody::method<ode::adaptive<>::vern98>;
    using gr15 = nbody::method<ode::adaptive<>::gr15>;
};
} // namespace astro
