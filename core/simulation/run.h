/** @file
 * Configure recording and attach a reporter for a single run.
 */
#pragma once

#include "recording/recorder.h"
#include "core/ode/base/ode_fixed.h"
#include <utility>

namespace astro::nbody
{
/** A reusable run records velocities by default. Reporting is opt-in. */
struct run_options
{
    std::size_t save_every = 1;
    std::optional<sample_time> save_interval{};
    std::vector<sample_time> save_times{};
    std::vector<particle::particle_id> particles{};
    bool save_velocities = true;
    bool initial = true;
    bool final = true;
    unit_labels units{};
    std::size_t diagnostics_every = 0;
    diagnostic_options diagnostics{};
    /// Fixed methods default to the nearest full step. Adaptive methods always target the exact horizon.
    std::optional<ode::endpoint_policy> endpoint{};

    /// Transfer sampling options to a recorder without copying large selections.
    record_options recording() &&
    {
        return {save_every, save_interval, std::move(save_times), std::move(particles), save_velocities,
                initial,    final,         std::move(units),      diagnostics_every,    diagnostics};
    }
};

namespace detail
{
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
