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

template <math::floating_point real> void check_diagnostic_count(const run_metadata<real> &run, std::size_t size)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    const auto every = settings->diagnostics.save_every;
    const auto expected = every ? counts.accepted / every : 0;
    throw_if(size > expected || (!interrupted && size != expected),
             "Diagnostic count differs from accepted-step cadence");
}

inline void check_diagnostic_counts(run_counts counts, run_counts previous, const diagnostic_options &options)
{
    const auto &[last_accepted, last_rejected, last_evaluations] = previous;
    const auto &[accepted, rejected, evaluations] = counts;
    const auto &[every, steps, check_evaluations, check_rejections] = options;
    throw_if((check_evaluations && evaluations < last_evaluations) || (check_rejections && rejected < last_rejected),
             "Decreasing diagnostic counters");
}

inline void check_diagnostic_columns(const auto &samples, const diagnostic_options &options)
{
    const auto &[every, use_steps, use_evaluations, use_rejections] = options;
    const auto &[times, timesteps, evaluations, rejections] = samples;
    const auto size = times.size();
    throw_if(timesteps.size() != (use_steps ? size : 0) || evaluations.size() != (use_evaluations ? size : 0) ||
             rejections.size() != (use_rejections ? size : 0),
             "Diagnostic columns differ from recording settings");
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
    throw_if(!every || (interval && !numeric::positive_finite(*interval)),
             "Recording intervals must be positive and finite");
    throw_if((interval && scheduled) || (every != 1 && (interval || scheduled)), "Select one recording cadence");
}

template <math::floating_point real> void check_settings(const run_settings<real> &settings)
{
    const auto &[name, method, dt, adaptive] = settings.solver();
    const auto &[config, labels, refs, size, bodies] = settings.source();
    const auto &[every, interval, schedule] = settings.cadence();
    const auto &[velocities, initial, final] = settings.contents();
    throw_if(!valid_config(config) || size < bodies.size(), "Invalid recorded system");
    if (refs)
    {
        (void)refs->system();
    }
    constexpr auto valid_particle = [](const auto &body) {
        const auto &[id, label, mass, radius] = body;
        return math::physical::valid_mass(mass) && math::physical::valid_radius(radius);
    };
    throw_if(!std::ranges::all_of(bodies, valid_particle), "Invalid recorded particle");

    check_cadence(every, interval, !schedule.empty());
    check_times<real>(schedule);
    // A standalone initial state has no solver step or adaptive controller.
    if (method == "initial_conditions")
    {
        throw_if(dt != 0 || adaptive || !initial || !velocities, "Invalid initial state metadata");
        return;
    }
    ode::check_timestep(dt);
    if (adaptive)
    {
        const auto &[atol, rtol, minimum, maximum, retries, controller] = *adaptive;
        math::error::check_tolerances(atol, rtol);
        ode::check_timestep_bounds(minimum, maximum);
        throw_if(!numeric::in_closed_range(dt, minimum, maximum), "Recorded timestep outside adaptive bounds");
    }
}

/** Empty runs and zero-step recordings can have equal endpoints. */
template <math::floating_point real> void check_run(const run_metadata<real> &run, std::size_t frames, bool velocities)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    throw_if(!settings || samples != frames, "Metadata does not match trajectory dimensions");
    throw_if(settings->velocities != velocities, "Metadata does not match trajectory dimensions");
    throw_if(settings->method == "initial_conditions" &&
             (frames != 1 || start != end || counts != run_counts{} || interrupted),
             "Expected one initial state without integration");
    throw_if(!numeric::finite(start) || !numeric::finite(end) || end < start, "Invalid recording time bounds");
}
} // namespace astro::nbody::detail
