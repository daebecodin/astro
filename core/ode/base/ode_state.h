/** @file */
#pragma once

#include "math/concepts.h"
#include "math/numeric/numerical.h"
#include "math/storage/vec3_soa.h"
#include "math/throw_if.h"
#include <array>
#include <concepts>
#include <cstddef>
#include <stdexcept>
#include <type_traits>

namespace astro::ode
{
template <math::floating_point real> struct state;

template <math::floating_point real> struct derivative;

/** Check that both fields contain the same number of complete vectors. */
template <math::floating_point real>
[[nodiscard]] constexpr bool matching_fields(const vec3_soa<real> &first, const vec3_soa<real> &second) noexcept
{
    return equal_dimensions(first) && equal_dimensions(second) && first.size() == second.size();
}

/** Check all position and velocity component lengths. */
template <math::floating_point real> [[nodiscard]] constexpr bool valid_size(const state<real> &state) noexcept
{
    const auto &[pos, vel] = state;
    return matching_fields(pos, vel);
}

/** Check all velocity and acceleration component lengths. */
template <math::floating_point real> [[nodiscard]] constexpr bool valid_size(const derivative<real> &slope) noexcept
{
    const auto &[drdt, dvdt] = slope;
    return matching_fields(drdt, dvdt);
}

/** Position and velocity at index i belong to the same particle. */
template <math::floating_point real> struct state
{
    vec3_soa<real> pos; /**< Particle positions. */
    vec3_soa<real> vel; /**< Particle velocities. */

    /** Exchange the arrays of two states without a temporary one. */
    friend constexpr void swap(state &a, state &b) noexcept
    {
        swap(a.pos, b.pos);
        swap(a.vel, b.vel);
    }

    /** Count particles using the position field. */
    constexpr std::size_t size() const noexcept
    {
        return pos.size();
    }

    /** Check that all six coordinate arrays have equal length. */
    [[nodiscard]] constexpr bool valid_size() const noexcept
    {
        return ode::valid_size(*this);
    }

    /** Reserve space for both fields without changing the particle count. */
    constexpr void reserve(std::size_t n)
    {
        pos.reserve(n);
        vel.reserve(n);
    }

    /**
     * Keep existing particles and zero new positions and velocities.
     * Solvers call this in every step, so a state that already has the size returns at once.
     */
    constexpr void resize(std::size_t n)
    {
        if (valid_size() && size() == n)
        {
            return;
        }
        reserve(n);
        pos.resize(n);
        vel.resize(n);
    }
};

/** Each particle contributes dr/dt = v and dv/dt = a. */
template <math::floating_point real> struct derivative
{
    vec3_soa<real> drdt; /**< Position derivatives (velocities). */
    vec3_soa<real> dvdt; /**< Velocity derivatives (accelerations). */

    /** Exchange the arrays of two derivatives without a temporary one. */
    friend constexpr void swap(derivative &a, derivative &b) noexcept
    {
        swap(a.drdt, b.drdt);
        swap(a.dvdt, b.dvdt);
    }

    /** Count particles using the position derivative. */
    constexpr std::size_t size() const noexcept
    {
        return drdt.size();
    }

    /** Check that all six derivative arrays have equal length. */
    [[nodiscard]] constexpr bool valid_size() const noexcept
    {
        return ode::valid_size(*this);
    }

    /** Reserve both derivative fields without changing their size. */
    constexpr void reserve(std::size_t n)
    {
        drdt.reserve(n);
        dvdt.reserve(n);
    }

    /** Keep existing derivatives and zero new entries. Buffers that already have the size return at once. */
    constexpr void resize(std::size_t n)
    {
        if (valid_size() && size() == n)
        {
            return;
        }
        reserve(n);
        drdt.resize(n);
        dvdt.resize(n);
    }
};

/** Reject inconsistent lengths before scanning for non-finite coordinates. */
template <math::floating_point real> void check_sol_integrity(const state<real> &state)
{
    throw_if<std::logic_error>(!valid_size(state), "Invalid solution");

    const auto &[positions, velocities] = state;
    for (std::size_t i = 0; i < state.size(); ++i)
    {
        const bool valid_pos = numeric::finite(positions.at(i));
        const bool valid_vel = numeric::finite(velocities.at(i));
        if (!valid_pos || !valid_vel)
        {
            throw std::runtime_error("Solution has a NaN or infinite position or velocity");
        }
    }
}

namespace detail
{
template <math::floating_point real>
constexpr void accumulate_field(vec3_soa<real> &target, const vec3_soa<real> &source, real scale)
{
    auto &[tx, ty, tz] = target;
    const auto &[sx, sy, sz] = source;
    for (std::size_t i = 0; i < target.size(); ++i)
    {
        tx[i] += scale * sx[i];
        ty[i] += scale * sy[i];
        tz[i] += scale * sz[i];
    }
}

} // namespace detail
/** Apply target += scale × source in place. All component lengths must match. */
template <math::floating_point real>
constexpr void add_scaled(vec3_soa<real> &target, const vec3_soa<real> &source, std::type_identity_t<real> scale)
{
    const bool compatible = matching_fields(target, source);
    throw_if(!compatible, "Vector field dimensions must match");

    detail::accumulate_field(target, source, scale);
}

/** Apply y += h k to position and velocity after checking both field sizes. */
template <math::floating_point real>
constexpr void add_scaled(state<real> &state, const derivative<real> &slope, std::type_identity_t<real> scale)
{
    const bool compatible = valid_size(state) && valid_size(slope) && state.size() == slope.size();
    throw_if(!compatible, "State and derivative dimensions must match");

    auto &[pos, vel] = state;
    const auto &[drdt, dvdt] = slope;
    detail::accumulate_field(pos, drdt, scale);
    detail::accumulate_field(vel, dvdt, scale);
}

/**
 * target = start + scale0 slope0 + scale1 slope1 + ... in one pass over the particles.
 *
 * Each value adds its terms in the given order, so it rounds exactly like one add_scaled() per slope. Copying the
 * start state first and then visiting it once per slope takes longer than the gravity of a few bodies.
 */
template <math::floating_point real, std::same_as<derivative<real>>... Slopes>
constexpr void combine(state<real> &target, const state<real> &start, const std::array<real, sizeof...(Slopes)> &scales,
                       const Slopes &...slopes)
{
    const bool compatible = valid_size(start) && ((valid_size(slopes) && slopes.size() == start.size()) && ...);
    throw_if(!compatible, "State and derivative dimensions must match");
    target.resize(start.size());

    const auto axis = [&](auto &out, const auto &in, const auto &...slope) {
        for (std::size_t i = 0; i < in.size(); ++i)
        {
            real value = in[i];
            std::size_t j = 0;
            ((value += scales[j++] * slope[i]), ...);
            out[i] = value;
        }
    };
    math::detail::for_each_axis(axis, target.pos, start.pos, slopes.drdt...);
    math::detail::for_each_axis(axis, target.vel, start.vel, slopes.dvdt...);
}
} // namespace astro::ode
