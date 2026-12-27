#pragma once

#include "core/ode/base/ode_validation.h"
#include "core/physics/physical_validation.h"
#include "math/numeric/error.h"
#include "metadata.h"

#include <algorithm>
#include <span>
#include <stdexcept>

namespace astro::nbody::detail
{
/** Validate chronological order within a selection and across chunk boundaries. */
template <math::floating_point real> void check_times(std::span<const real> times, const real *previous = nullptr)
{
    for (const auto &time : times)
    {
        if (!numeric::finite(time) || (previous && time <= *previous))
        {
            throw std::invalid_argument("Trajectory times must be finite and increasing");
        }
        previous = &time;
    }
}

inline void check_diagnostic_options(const diagnostic_options &options)
{
    const auto &[every, timesteps, evaluations, rejections] = options;
    if (!every)
    {
        throw std::invalid_argument("Invalid diagnostic interval");
    }
    if (!timesteps && !evaluations && !rejections)
    {
        throw std::invalid_argument("Select at least one diagnostic quantity");
    }
}

template <math::floating_point real> void check_diagnostic_count(const run_metadata<real> &run, std::size_t size)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    const auto every = settings->diagnostics.save_every;
    const auto expected = every ? counts.accepted / every : 0;
    if (size > expected || (!interrupted && size != expected))
    {
        throw std::invalid_argument("Diagnostic count differs from accepted-step cadence");
    }
}

inline void check_diagnostic_counts(run_counts counts, run_counts previous, const diagnostic_options &options)
{
    const auto &[last_accepted, last_rejected, last_evaluations] = previous;
    const auto &[accepted, rejected, evaluations] = counts;
    const auto &[every, steps, check_evaluations, check_rejections] = options;
    if ((check_evaluations && evaluations < last_evaluations) || (check_rejections && rejected < last_rejected))
    {
        throw std::invalid_argument("Decreasing diagnostic counters");
    }
}

inline void check_diagnostic_columns(const auto &samples, const diagnostic_options &options)
{
    const auto &[every, use_steps, use_evaluations, use_rejections] = options;
    const auto &[times, timesteps, evaluations, rejections] = samples;
    const auto size = times.size();
    if (timesteps.size() != (use_steps ? size : 0) || evaluations.size() != (use_evaluations ? size : 0) ||
        rejections.size() != (use_rejections ? size : 0))
    {
        throw std::invalid_argument("Diagnostic columns differ from recording settings");
    }
}

template <math::floating_point real> void check_diagnostic_history(const auto &samples)
{
    const auto &[times, timesteps, evaluations, rejections] = samples;
    check_times<real>(times);
    for (const auto dt : timesteps)
    {
        ode::check_timestep(dt);
    }
    if (!std::ranges::is_sorted(evaluations) || !std::ranges::is_sorted(rejections))
    {
        throw std::invalid_argument("Decreasing diagnostic counters");
    }
}

/** A schedule or interval replaces the default every-step cadence. */
inline void check_cadence(std::size_t every, const auto &interval, bool scheduled)
{
    if (!every || (interval && !numeric::positive_finite(*interval)))
    {
        throw std::invalid_argument("Recording intervals must be positive and finite");
    }
    if ((interval && scheduled) || (every != 1 && (interval || scheduled)))
    {
        throw std::invalid_argument("Select one recording cadence");
    }
}

template <math::floating_point real> void check_settings(const run_settings<real> &settings)
{
    const auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
                 initial, final, diagnostics] = settings;
    if (!valid_config(config) || size < bodies.size())
    {
        throw std::invalid_argument("Invalid recorded system");
    }
    if (refs)
    {
        (void)refs->system();
    }
    constexpr auto valid_particle = [](const auto &body) {
        const auto &[id, label, mass, radius] = body;
        return math::physical::valid_mass(mass) && math::physical::valid_radius(radius);
    };
    if (!std::ranges::all_of(bodies, valid_particle))
    {
        throw std::invalid_argument("Invalid recorded particle");
    }

    check_cadence(every, interval, !schedule.empty());
    check_times<real>(schedule);
    // A standalone initial state has no solver step or adaptive controller.
    if (method == "initial_conditions")
    {
        if (dt != 0 || adaptive || !initial || !velocities)
        {
            throw std::invalid_argument("Invalid initial state metadata");
        }
        return;
    }
    ode::check_timestep(dt);
    if (adaptive)
    {
        const auto &[atol, rtol, minimum, maximum, retries, controller] = *adaptive;
        math::error::check_tolerances(atol, rtol);
        ode::check_timestep_bounds(minimum, maximum);
        if (!numeric::in_closed_range(dt, minimum, maximum))
        {
            throw std::invalid_argument("Recorded timestep outside adaptive bounds");
        }
    }
}

/** Empty runs and zero-step recordings can have equal endpoints. */
template <math::floating_point real> void check_run(const run_metadata<real> &run, std::size_t frames, bool velocities)
{
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    if (!settings || samples != frames)
    {
        throw std::invalid_argument("Metadata does not match trajectory dimensions");
    }
    const auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule,
                 has_velocities, initial, final, diagnostics] = *settings;
    if (has_velocities != velocities)
    {
        throw std::invalid_argument("Metadata does not match trajectory dimensions");
    }
    if (method == "initial_conditions" && (frames != 1 || start != end || counts != run_counts{} || interrupted))
    {
        throw std::invalid_argument("Expected one initial state without integration");
    }
    if (!numeric::finite(start) || !numeric::finite(end) || end < start)
    {
        throw std::invalid_argument("Invalid recording time bounds");
    }
}
} // namespace astro::nbody::detail
