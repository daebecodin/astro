/** @file
 * One set of recording options for run(), run_steps(), recorder and io::hdf5::record().
 */
#pragma once

#include "core/ode/base/ode_fixed.h"
#include "metadata.h"
#include "save_schedule.h"

#include <optional>
#include <vector>

namespace astro::nbody
{
/**
 * Choose what a simulation saves and where it stops. Every field is optional.
 *
 *     sim.run(years(2), {.save = every(days(10)), .diagnostics = {.save_every = 5}});
 *
 * - `save` is one of `every_steps(3)`, `every(days(10))` and `at_times({years(1), years(2)})`.
 *   The default saves every accepted step.
 * - An empty `particles` selection records every particle in system order.
 * - Velocities are saved by default, because restarts, energies and orbital elements need them.
 *   Turning them off halves the memory or disk space for coordinates.
 */
struct run_options
{
    save_schedule save{};
    std::vector<particle::particle_id> particles{};
    bool save_velocities = true;
    bool initial = true;
    bool final = true;
    unit_labels units{};
    /** Solver statistics, off by default. `diagnostics.save_every` counts accepted steps. */
    diagnostic_options diagnostics{};
    /**
     * Where a run with a duration stops. The default is the exact time. Fixed methods can keep
     * full steps instead, for example with `endpoint::fixed_step_nearest`. A recorder or a step
     * count has no end time, so setting an endpoint there throws std::invalid_argument.
     */
    std::optional<ode::endpoint> endpoint{};

    bool operator==(const run_options &) const = default;
};
} // namespace astro::nbody
