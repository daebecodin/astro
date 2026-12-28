/** @file
 * One set of recording options for run(), record(), record_steps(), recorder and io::record().
 */
#pragma once

#include "core/ode/base/ode_fixed.h"
#include "metadata.h"
#include "units/quantity/quantity_input.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace astro::nbody
{
using sample_time = astro::time_input;

/**
 * Choose what a simulation saves and where it stops. Every field is optional.
 *
 *     sim.run(years(2), {.save_interval = days(10), .diagnostics = {.save_every = 5}});
 *
 * - Use one of `save_every`, `save_interval` and `save_times`.
 * - An empty `particles` selection records every particle in system order.
 * - Velocities are saved by default, because restarts, energies and orbital elements need them.
 *   Turning them off halves the memory or disk space for coordinates.
 */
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
    /** Solver statistics, off by default. `diagnostics.save_every` counts accepted steps. */
    diagnostic_options diagnostics{};
    /**
     * Where a run with a duration stops. Fixed methods default to the nearest full step, and
     * adaptive methods always stop at the exact time. A recorder or a step count has no end time,
     * so setting a policy there throws std::invalid_argument.
     */
    std::optional<ode::endpoint_policy> endpoint{};

    bool operator==(const run_options &) const = default;
};
} // namespace astro::nbody
