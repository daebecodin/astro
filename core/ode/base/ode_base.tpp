/** @file */
#pragma once

#include "math/numeric/numerical.h"
#include "ode_base.h"
#include "math/throw_if.h"
#include <stdexcept>
#include <utility>

namespace astro::ode
{
template <typename Integrator, math::floating_point real>
ode_base<Integrator, real>::ode_base(std::string name, std::string method, real dt)
    : name_{std::move(name)}, method_{std::move(method)}, dt_{dt}
{
    /* Establish the same timestep constraints that set_dt() enforces later. */
    check_timestep(dt);
}

namespace detail
{
template <math::floating_point real> void check_initial_conditions(real t, const state<real> &initial_state)
{
    const bool t_finite = numeric::finite(t);
    throw_if(!t_finite, "t must be finite");

    /* Check array lengths here. The pre-solve check scans the particle values. */
    const bool initial_valid = valid_size(initial_state);
    throw_if(!initial_valid, "Invalid initial conditions");
}
} // namespace detail

template <typename Integrator, math::floating_point real>
void ode_base<Integrator, real>::initialize(real t, const state<real> &initial_state)
{
    detail::check_initial_conditions(t, initial_state);

    /*
     * Copy into independent storage first. If allocation fails, the previous
     * solution, time and counters remain intact.
     */
    state<real> temp{initial_state};
    sol_ = std::move(temp);
    t_ = t;
    last_dt_ = 0;
    nstep_ = 0;
    neval_ = 0;
    if constexpr (requires { integrator().reset_rejections(); })
    {
        integrator().reset_rejections();
    }
    initialized_ = true;
}

/** Count a derivative evaluation only after the callback returns successfully. */
template <typename Integrator, math::floating_point real>
void ode_base<Integrator, real>::evaluate(ode_function<real> auto &function, real t, const state<real> &state,
                                          derivative<real> &out)
{
    function(t, state, out);
    ++neval_;
}

/** Check the step interval. Zero disables periodic checks. */
template <typename Integrator, math::floating_point real>
[[nodiscard]] bool should_check_integrity(const ode_base<Integrator, real> &solver) noexcept
{
    const std::size_t interval = solver.get_icheck();
    return interval != 0 && solver.get_nstep() % interval == 0;
}

/**
 * Validate the timestep, and the initial state before its first step.
 *
 * Later states come from the solver, which scans each one that a solve returns. Scanning it here
 * as well would slow down a series of short solves.
 */
template <typename Integrator, math::floating_point real> void check_pre_solve(const ode_base<Integrator, real> &solver)
{
    check_initialized(solver.is_initialized());
    throw_if<std::logic_error>(!valid_timestep(solver.get_dt()), "Invalid value for dt");

    if (numeric::zero(solver.get_nstep()))
    {
        check_sol_integrity(solver.get_sol());
    }
}

/**
 * Validate the state that a solve returns, even when periodic checks are off.
 *
 * Periodic checks miss the steps after the last full interval. Without this scan, a force that
 * fails there would return NaN without an error.
 */
template <typename Integrator, math::floating_point real>
void check_post_solve(const ode_base<Integrator, real> &solver)
{
    check_sol_integrity(solver.get_sol());
}

/** Adaptive retries remain inside step and never reach the observer. */
template <typename Integrator, math::floating_point real>
void ode_base<Integrator, real>::solve_steps(ode_function<real> auto &function, std::size_t steps,
                                             step_observer auto &&accepted)
{
    if (numeric::zero(steps))
    {
        return;
    }
    check_pre_solve(*this);
    for (std::size_t i = 0; i < steps; ++i)
    {
        integrator().step(function);
        accepted();
    }
    check_post_solve(*this);
}

template <typename Integrator, math::floating_point real, ode_function<real> Function>
void solve_steps(ode_base<Integrator, real> &solver, Function &function, std::size_t steps)
{
    solver.solve_steps(function, steps);
}
} // namespace astro::ode
