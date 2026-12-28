#pragma once

#include "ode_leapfrog.h"
#include <concepts>

namespace astro::ode
{
template <math::floating_point real> ode_leapfrog<real>::ode_leapfrog(real dt) : base_type("Leapfrog", "Leapfrog", dt)
{
}

namespace detail
{
/**
 * The first half kick gives v_half = v + (dt/2) a. Drift by dt v_half. One pass over the particles writes both
 * to target, so the start state is not copied first.
 */
template <math::floating_point real>
void kick_and_drift(state<real> &target, const state<real> &start, const derivative<real> &slope, real dt)
{
    throw_if(!matching_fields(start.vel, slope.dvdt), "Vector field dimensions must match");
    target.resize(start.size());

    const real half = dt / real{2};
    const auto axis = [&](auto &out_pos, auto &out_vel, const auto &pos, const auto &vel, const auto &acc) {
        for (std::size_t i = 0; i < pos.size(); ++i)
        {
            const real v_half = vel[i] + half * acc[i];
            out_vel[i] = v_half;
            out_pos[i] = pos[i] + dt * v_half;
        }
    };
    math::detail::for_each_axis(axis, target.pos, target.vel, start.pos, start.vel, slope.dvdt);
}
} // namespace detail

/** Work on a copy so a failed second evaluation leaves the initial state intact. */
template <math::floating_point real> void ode_leapfrog<real>::step_(ode_function<real> auto &function, real dt)
{
    this->prepare_workspace(this->get_size());
    auto &[slope] = this->k_;

    this->evaluate(function, this->t_, this->sol_, slope);
    detail::kick_and_drift(trial_, this->sol_, slope, dt);

    /*
     * The positions are at t + dt but velocities are still at the half step.
     * The final kick therefore requires velocity-independent acceleration.
     */
    this->evaluate(function, this->t_ + dt, trial_, slope);
    add_scaled(trial_.vel, slope.dvdt, dt / real{2});
    std::ranges::swap(this->sol_, trial_);
}
} // namespace astro::ode
