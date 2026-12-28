/** @file
 * Predict how many steps and frames a run takes, before it starts.
 */
#pragma once

#include "core/ode/base/ode_fixed.h"
#include "core/ode/base/ode_validation.h"

#include <cmath>

namespace astro::nbody::detail
{
/**
 * Round n = (target - start) / dt to the whole number of steps that an endpoint policy takes.
 *
 *   exact, fixed_step_after   ceil(n)
 *   fixed_step_before         floor(n)
 *   fixed_step_nearest        round(n), keeping the earlier step on a tie
 */
template <class R> R round_steps(R steps, ode::endpoint endpoint)
{
    using enum ode::endpoint;
    switch (endpoint)
    {
    case exact:
    case fixed_step_after:
        return std::ceil(steps);
    case fixed_step_before:
        return std::floor(steps);
    case fixed_step_nearest:
        break;
    }
    /* Match the solver, which keeps the earlier time on a tie. */
    const R before = std::floor(steps);
    return steps - before > R{0.5} ? before + 1 : before;
}

/**
 * Predict how many fixed steps a run takes. See round_steps() for the endpoint policies.
 *
 * Division can turn 300 steps into 300.0000001, so a whole number of steps is accepted first
 * using the solver's own roundoff rule. The check needs at least one step because an oversized
 * dt would otherwise report zero.
 *
 * This remains an estimate. Roundoff accumulated over a long run can change the result by one
 * for the full-step policies.
 */
template <class R> R estimated_steps(R start, R target, R dt, ode::endpoint endpoint)
{
    const R steps = (target - start) / dt;
    const R whole = std::round(steps);
    if (whole > 0 && ode::detail::solve_done(start + whole * dt, dt, target))
    {
        return whole;
    }
    return round_steps(steps, endpoint);
}

/** Predict the saved frames of an evenly sampled run that keeps its first and last state. */
template <class R> R estimated_frames(R start, R target, R interval)
{
    return 1 + std::ceil((target - start) / interval);
}
} // namespace astro::nbody::detail
