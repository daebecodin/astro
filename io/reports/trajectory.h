/** @file
 * Summarize a recording or inspect one frame without advancing a simulation.
 */
#pragma once

#include "core/range_views.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include "particles.h"
#include "simulation.h"

namespace io
{
/// Print actual counters when available, otherwise describe the stored dimensions.
template <class R> void print(const nbody::trajectory<R> &history, format fmt = {})
{
    if (const auto &metadata = history.metadata())
    {
        const auto &run = *metadata;
        detail::summary(fmt, run, detail::display_clock(run));
    }
    else
    {
        std::println(fmt.stream(), "Particles: {}  Frames: {}", history.particle_count(), history.frame_count());
    }
}

namespace detail
{
/// Only an actual sample at the recorded start can be presented as the initial state.
inline void check_initial(const auto &file, auto time)
{
    const auto &metadata = file.metadata();
    astro::throw_if(!metadata || time != metadata->start_time,
                    "Initial epoch is missing or unverifiable. Inspect frame 0 explicitly.");
}

/// Share the frame presentation between owned file frames and borrowed in-memory frames.
inline void print_frame(const auto &history, std::size_t index, const format &fmt, bool initial = false)
{
    const auto &[time, positions, velocities] = history.frame(index);
    if (initial)
    {
        check_initial(history, time);
    }
    auto &out = fmt.stream();
    std::println(out, "Frame {}   Time {}", index, fmt.number(time));
    columns(out, velocities.has_value());
    const auto ids = history.ids();
    const auto &metadata = history.metadata();
    for (const auto &[i, id] : astro::detail::enumerate(ids))
    {
        /* Select one body from the velocity columns, or stay empty for position-only recordings. */
        const auto velocity = velocities.transform([&](const auto &columns) { return columns.at(i); });
        if (metadata)
        {
            const auto &[key, name, mass, radius] = metadata->settings->particles.at(i);
            row(fmt, id, name, fmt.number(mass), positions.at(i), velocity);
        }
        else
        {
            row(fmt, id, "-", "-", positions.at(i), velocity);
        }
    }
}
} // namespace detail

/// Print a zero-based recorded frame, including positions-only recordings.
template <class R> void print(const nbody::trajectory<R> &history, std::size_t index, format fmt = {})
{
    detail::print_frame(history, index, fmt);
}
} // namespace io
