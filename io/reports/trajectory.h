/** @file
 * Summarize a recording or inspect one frame without advancing a simulation.
 */
#pragma once

#include "core/range_views.h"
#include "io/namespaces.h"
#include "particles.h"
#include "simulation.h"

namespace io
{
namespace detail
{
/// Print actual counters when available, otherwise describe the stored dimensions.
inline void print_recording(const auto &history, const format &fmt)
{
    if (const auto &metadata = history.metadata())
    {
        summary(fmt, *metadata, display_clock(*metadata));
    }
    else
    {
        std::println(fmt.stream(), "Particles: {}  Frames: {}", history.particle_count(), history.frame_count());
    }
}

/// Share the frame presentation between owned file frames and borrowed in-memory frames.
inline void print_frame(const auto &history, std::size_t index, const format &fmt)
{
    const auto &[time, positions, velocities] = history.frame(index);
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
            const auto &body = metadata->settings->particles.at(i);
            row(fmt, id, body.name, fmt.number(body.mass), positions.at(i), velocity);
        }
        else
        {
            row(fmt, id, "-", "-", positions.at(i), velocity);
        }
    }
}
} // namespace detail

/// Summarize a run after it has finished.
template <class R> void print(const nbody::trajectory<R> &history, format fmt = {})
{
    detail::print_recording(history, fmt);
}

/// Print a zero-based recorded frame, including positions-only recordings.
template <class R> void print(const nbody::trajectory<R> &history, std::size_t index, format fmt = {})
{
    detail::print_frame(history, index, fmt);
}
} // namespace io
