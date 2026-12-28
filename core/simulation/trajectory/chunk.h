#pragma once

#include "core/settings.h"
#include "math/storage/vec3_soa.h"
#include "math/throw_if.h"

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

namespace astro::nbody::detail
{
/** Frames are numbered from zero to count - 1. */
inline void check_frame(std::size_t index, std::size_t count)
{
    throw_if<std::out_of_range>(index >= count, "Unknown trajectory frame");
}

/** Velocities are optional in a recording, so reading them needs this check first. */
inline void check_velocities(bool recorded)
{
    throw_if<std::logic_error>(!recorded, "Trajectory velocities were not recorded");
}

/** Consecutive frames share coordinate buffers in the trajectory's particle order. */
template <math::floating_point real> struct chunk_type
{
    std::vector<real> times;
    vec3_soa<real> positions;
    vec3_soa<real> velocities;

    /** Borrow one frame of a field. Frames lie one after another, each with one entry per particle. */
    [[nodiscard]] static vec3_soa_view<real> row(const vec3_soa<real> &field, std::size_t frame, std::size_t particles)
    {
        const auto &[x, y, z] = field;
        const auto slice = [&](std::span<const real> axis) { return axis.subspan(frame * particles, particles); };
        return {slice(x), slice(y), slice(z)};
    }

    /** Budget one timestamp and three or six coordinates per particle per frame. */
    [[nodiscard]] static constexpr std::size_t capacity(std::size_t particles, bool velocities) noexcept
    {
        constexpr std::size_t available = settings::max_batch_bytes / sizeof(real);
        const std::size_t components = velocities ? 6 : 3;
        if (particles > (available - 1) / components)
        {
            return 1;
        }
        return std::min(available / (1 + particles * components), settings::max_batch_rows);
    }

    /** Reserve timestamps last so their capacity signals that all fields are ready. */
    void reserve(std::size_t frames, std::size_t particles, bool record_velocities)
    {
        const auto entries = frames * particles;
        positions.reserve(entries);
        if (record_velocities)
        {
            velocities.reserve(entries);
        }
        times.reserve(frames);
    }

    /** Both storage destinations copy a borrowed sample into a reserved batch. */
    void append(real time, const auto &state, bool record_velocities)
    {
        const auto &[pos, vel] = state;
        positions.append(pos);
        if (record_velocities)
        {
            velocities.append(vel);
        }
        times.push_back(time);
    }

    /** Retain allocated storage for the next batch of output. */
    void clear()
    {
        times.clear();
        positions.resize(0);
        velocities.resize(0);
    }
};
} // namespace astro::nbody::detail
