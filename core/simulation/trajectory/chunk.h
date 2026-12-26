#pragma once

#include "math/storage/vec3_soa.h"

#include <algorithm>
#include <cstddef>
#include <mdspan>
#include <span>
#include <stdexcept>
#include <vector>

namespace astro::nbody::detail
{
    /** Consecutive frames share coordinate buffers in the trajectory's particle order. */
    template<math::floating_point real>
    struct chunk_type
    {
        std::vector<real> times;
        vec3_soa<real> positions;
        vec3_soa<real> velocities;

        /** A chunk is rectangular. Each axis has its own [frame, particle] buffer. */
        using axis = std::mdspan<const real, std::dextents<std::size_t, 2>>;
        struct coordinates
        {
            axis x, y, z;

            [[nodiscard]] vec3<real> at(std::size_t frame, std::size_t slot) const
            {
                if (frame >= x.extent(0) || slot >= x.extent(1))
                    throw std::out_of_range("Unknown trajectory coordinate");
                return {x[frame, slot], y[frame, slot], z[frame, slot]};
            }

            [[nodiscard]] vec3_soa_view<real> row(std::size_t frame) const
            {
                if (frame >= x.extent(0))
                    throw std::out_of_range("Unknown trajectory frame");
                const auto slice = [frame](axis a) -> std::span<const real> {
                    return {a.data_handle() + frame * a.stride(0), a.extent(1)};
                };
                return {slice(x), slice(y), slice(z)};
            }
        };

        [[nodiscard]] coordinates grid(const vec3_soa<real>& field, std::size_t particles) const
        {
            const auto& [x, y, z] = field;
            const auto rows = times.size();
            return {axis{x.data(), rows, particles}, axis{y.data(), rows, particles},
                    axis{z.data(), rows, particles}};
        }

        /** Budget one timestamp and three or six coordinates per particle per frame. */
        [[nodiscard]] static constexpr std::size_t capacity(std::size_t particles,
                                                           bool velocities) noexcept
        {
            constexpr std::size_t available = 8 * 1024 * 1024 / sizeof(real);
            constexpr std::size_t max_frames = 4096;
            const std::size_t components = velocities ? 6 : 3;
            if (particles > (available - 1) / components)
                return 1;
            return std::min(available / (1 + particles * components), max_frames);
        }

        /** Reserve timestamps last so their capacity signals that all fields are ready. */
        void reserve(std::size_t frames, std::size_t particles, bool record_velocities)
        {
            const auto entries = frames * particles;
            positions.reserve(entries);
            if (record_velocities)
                velocities.reserve(entries);
            times.reserve(frames);
        }

        /** Both storage destinations copy a borrowed sample into a reserved batch. */
        void append(real time, const auto& state, bool record_velocities)
        {
            const auto& [pos, vel] = state;
            positions.append(pos);
            if (record_velocities)
                velocities.append(vel);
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
}
