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
 * Resolve an optional endpoint for one solver type.
 *
 * An empty request selects the nearest full step for fixed solvers and the exact target for
 * adaptive ones. run() and io::hdf5::record() fill in exact before they call this.
 *
 * Throws std::invalid_argument if an adaptive solver is given any endpoint except exact.
 * Call it before opening a file or resetting a recorder, so a rejected request has no
 * side effects.
 */
template <math::floating_point real, class Solver>
constexpr ode::endpoint resolve_endpoint(std::optional<ode::endpoint> requested)
{
    using enum ode::endpoint;
    if constexpr (fixed_solver<real, Solver>)
    {
        return requested.value_or(fixed_step_nearest);
    }
    else
    {
        throw_if(requested.value_or(exact) != exact, "Adaptive solvers require the exact endpoint");
        return exact;
    }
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

/**
 * Give the benchmark access to simulation::profile(), which is not part of the public API.
 * `observe` runs after each accepted step and before its state is copied, so wall times leave
 * out the copying.
 */
template <class Simulation> class profiled_run
{
    Simulation &sim_;

  public:
    explicit profiled_run(Simulation &sim) : sim_(sim)
    {
    }

    [[nodiscard]] auto run(auto duration, run_options options, auto &&observe)
    {
        return sim_.profile(duration, std::move(options), observe);
    }
};
} // namespace detail
} // namespace astro::nbody
