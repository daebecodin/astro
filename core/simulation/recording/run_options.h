/** @file
 * One set of recording options for run(), run_steps(), recorder and io::hdf5::run().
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
 * Velocities are saved by default, because restarts, energies and orbital elements need them.
 *
 * Fields and examples: https://daebecodin.github.io/astro/api/recording/#recording-trajectories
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
