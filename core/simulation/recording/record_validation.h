#pragma once

#include "core/ode/base/ode_validation.h"
#include "core/physics/physical_validation.h"
#include "math/numeric/error.h"
#include "metadata.h"
#include "math/throw_if.h"

#include <algorithm>
#include <span>

namespace astro::nbody::detail
{
/** Validate chronological order within a selection and across chunk boundaries. */
template <math::floating_point real> void check_times(std::span<const real> times, const real *previous = nullptr)
{
    for (const auto &time : times)
    {
        throw_if(!numeric::finite(time) || (previous && time <= *previous),
                 "Trajectory times must be finite and increasing");
        previous = &time;
    }
}

inline void check_diagnostic_options(const diagnostic_options &options)
{
    const auto &[every, timesteps, evaluations, rejections] = options;
    throw_if(!every, "Invalid diagnostic interval");
    throw_if(!timesteps && !evaluations && !rejections, "Select at least one diagnostic quantity");
}

/** An interrupted run can miss its last samples. A finished run must have all of them. */
template <math::floating_point real> void check_diagnostic_count(const run_metadata<real> &run, std::size_t size)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    const auto every = settings->diagnostics.save_every;
    const auto expected = every ? counts.accepted / every : 0;
    const bool complete = size == expected;
    const bool cut_short = interrupted && size < expected;
    throw_if(!complete && !cut_short, "Diagnostic count differs from accepted-step cadence");
}

/** Counters only grow during a run. Counters that are not recorded are not compared. */
inline void check_diagnostic_counts(run_counts counts, run_counts previous, const diagnostic_options &options)
{
    const auto &[last_accepted, last_rejected, last_evaluations] = previous;
    const auto &[accepted, rejected, evaluations] = counts;
    const bool fewer_evaluations = options.evaluations && evaluations < last_evaluations;
    const bool fewer_rejections = options.rejections && rejected < last_rejected;
    throw_if(fewer_evaluations || fewer_rejections, "Decreasing diagnostic counters");
}

/** A selected column has one value per time. Other columns stay empty. */
inline void check_diagnostic_columns(const auto &samples, const diagnostic_options &options)
{
    visit_columns(samples, options, [rows = samples.times.size()](bool selected, const auto &column) {
        throw_if(column.size() != (selected ? rows : 0), "Diagnostic columns differ from recording settings");
    });
}

template <math::floating_point real> void check_diagnostic_history(const auto &samples)
{
    const auto &[times, timesteps, evaluations, rejections] = samples;
    check_times<real>(times);
    for (const auto dt : timesteps)
    {
        ode::check_timestep(dt);
    }
    throw_if(!std::ranges::is_sorted(evaluations) || !std::ranges::is_sorted(rejections),
             "Decreasing diagnostic counters");
}

/** A schedule or interval replaces the default every-step cadence. */
inline void check_cadence(std::size_t every, const auto &interval, bool scheduled)
{
    const bool valid_interval = !interval || numeric::positive_finite(*interval);
    throw_if(!every || !valid_interval, "Recording intervals must be positive and finite");

    const bool every_step = every == 1;
    const bool by_time = interval || scheduled;
    throw_if((interval && scheduled) || (by_time && !every_step), "Select one recording cadence");
}

/** Check gravity, the physical scales and the recorded particles. */
template <math::floating_point real> void check_recorded_system(const run_settings<real> &settings)
{
    const auto &[config, labels, refs, size, bodies] = settings.source();
    throw_if(!valid_config(config) || size < bodies.size(), "Invalid recorded system");
    if (refs)
    {
        /* Building the unit system rejects invalid scales. */
        (void)refs->system();
    }
    constexpr auto valid_particle = [](const auto &body) {
        const auto &[id, label, mass, radius] = body;
        return math::physical::valid_mass(mass) && math::physical::valid_radius(radius);
    };
    throw_if(!std::ranges::all_of(bodies, valid_particle), "Invalid recorded particle");
}

/** Check when frames are saved: one cadence, with increasing times. */
template <math::floating_point real> void check_save_schedule(const run_settings<real> &settings)
{
    const auto &[every, interval, schedule] = settings.cadence();
    check_cadence(every, interval, !schedule.empty());
    check_times<real>(schedule);
}

/** A saved starting state has no solver. It must hold its one frame, with velocities. */
template <math::floating_point real> void check_initial_state(const run_settings<real> &settings)
{
    const auto &[name, method, dt, adaptive] = settings.solver();
    const auto &[velocities, initial, final] = settings.contents();
    const bool has_solver = dt != 0 || adaptive;
    const bool has_state = initial && velocities;
    throw_if(has_solver || !has_state, "Invalid initial state metadata");
}

/** Check the first timestep and, for adaptive solvers, the tolerances and step bounds. */
template <math::floating_point real> void check_solver(const run_settings<real> &settings)
{
    const auto &[name, method, dt, adaptive] = settings.solver();
    ode::check_timestep(dt);
    if (!adaptive)
    {
        return;
    }
    const auto &[atol, rtol, minimum, maximum, retries, controller] = *adaptive;
    math::error::check_tolerances(atol, rtol);
    ode::check_timestep_bounds(minimum, maximum);
    throw_if(!numeric::in_closed_range(dt, minimum, maximum), "Recorded timestep outside adaptive bounds");
}

/** Check the complete description of a run before it is saved or after it is read. */
template <math::floating_point real> void check_settings(const run_settings<real> &settings)
{
    check_recorded_system(settings);
    check_save_schedule(settings);
    if (settings.method == initial_state_method)
    {
        check_initial_state(settings);
        return;
    }
    check_solver(settings);
}

/** Empty runs and zero-step recordings can have equal endpoints. */
template <math::floating_point real> void check_run(const run_metadata<real> &run, std::size_t frames, bool velocities)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    throw_if(!settings || samples != frames || settings->velocities != velocities,
             "Metadata does not match trajectory dimensions");

    const bool integrated = start != end || counts != run_counts{} || interrupted;
    throw_if(settings->method == initial_state_method && (frames != 1 || integrated),
             "Expected one initial state without integration");

    const bool finite_bounds = numeric::finite(start) && numeric::finite(end);
    throw_if(!finite_bounds || end < start, "Invalid recording time bounds");
}

/** Check a run summary against the frames and diagnostic samples that were recorded with it. */
template <math::floating_point real>
void check_recorded_run(const run_metadata<real> &run, std::size_t frames, bool velocities, std::size_t diagnostics)
{
    check_run(run, frames, velocities);
    check_diagnostic_count(run, diagnostics);
}
} // namespace astro::nbody::detail
