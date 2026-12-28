/** @file
 * Resolve where a run stops and attach a reporter to it.
 */
#pragma once

#include "recording/recorder.h"
#include "core/ode/base/ode_fixed.h"
#include "math/throw_if.h"
#include <concepts>
#include <optional>
#include <utility>

namespace astro::nbody
{
namespace detail
{
/** Fixed solvers accept an endpoint policy. Adaptive solvers always stop at the exact target. */
template <math::floating_point real, class Solver>
inline constexpr bool fixed_solver = std::derived_from<Solver, ode::ode_fixed<Solver, real>>;

/**
 * Resolve an optional endpoint policy for one solver type.
 *
 * Every duration-based run and recording uses this rule, so they all stop at the same
 * time for the same request. An empty request selects the nearest full step for fixed
 * solvers and the exact target for adaptive ones.
 *
 * Throws std::invalid_argument if an adaptive solver is given any policy except exact.
 * Call it before opening a file or resetting a recorder, so a rejected request has no
 * side effects.
 */
template <math::floating_point real, class Solver>
constexpr ode::endpoint_policy resolve_endpoint(std::optional<ode::endpoint_policy> requested)
{
    using enum ode::endpoint_policy;
    constexpr bool fixed = fixed_solver<real, Solver>;
    const auto endpoint = requested.value_or(fixed ? fixed_step_nearest : exact);
    throw_if(!fixed && endpoint != exact, "Adaptive solvers require the exact endpoint policy");
    return endpoint;
}

/// Borrow the simulation and own a reporter for the next call only.
template <class Simulation, class Reporter> class reported_run
{
    Simulation &sim_;
    Reporter reporter_;

  public:
    reported_run(Simulation &sim, Reporter reporter) : sim_(sim), reporter_(std::move(reporter))
    {
    }

    /// Forward recording settings through the simulation's existing integration loop.
    [[nodiscard]] auto run(time_input span, run_options options = {})
    {
        return sim_.run_impl(span, std::move(options), reporter_);
    }
};
} // namespace detail
} // namespace astro::nbody
