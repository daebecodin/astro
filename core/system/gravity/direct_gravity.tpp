#pragma once

#include "direct_gravity.h"
#include "math/numeric/numerical.h"
#include "math/throw_if.h"
#include "math/vector/vec.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace astro::nbody
{
namespace grav = math::grav;

namespace detail
{
/** Clearing the output must leave both the positions and the source masses intact. */
template <math::floating_point real>
void check_aliases(const vec3_soa<real> &positions, std::span<const real> masses, const vec3_soa<real> &acceleration)
{
    const auto n = positions.size();
    auto &[ax, ay, az] = acceleration;
    const bool aliases_input =
        &positions == &acceleration ||
        (n != 0 && (masses.data() == ax.data() || masses.data() == ay.data() || masses.data() == az.data()));
    throw_if(aliases_input, "Acceleration storage must be separate from gravity inputs");
}

/** Each particle index must address one mass and three components in both fields. */
template <math::floating_point real>
void check_storage(const vec3_soa<real> &positions, std::span<const real> masses, const vec3_soa<real> &acceleration)
{
    const auto n = positions.size();
    const bool compatible =
        equal_dimensions(positions) && equal_dimensions(acceleration) && masses.size() == n && acceleration.size() == n;
    throw_if(!compatible, "Gravity requires matching positions, masses and accelerations");
    check_aliases(positions, masses, acceleration);
}

/** Zero mass is valid for tracers. Reject invalid sources before clearing the output. */
template <math::floating_point real> void check_sources(const vec3_soa<real> &positions, std::span<const real> masses)
{
    const auto n = positions.size();
    for (std::size_t i = 0; i < n; ++i)
    {
        const bool valid = numeric::nonnegative_finite(masses[i]) && numeric::finite(positions.at(i));
        if (!valid)
        {
            throw std::invalid_argument("Gravity requires finite positions and finite nonnegative masses");
        }
    }
}

/** Square the softening length once in the precision used for pair calculations. */
template <math::floating_point real>
grav::constant_type<real> checked_softening_squared(grav::constant_type<real> G, real softening)
{
    throw_if(!numeric::positive_finite(G), "G must be positive and finite");
    return grav::checked_softening_squared(static_cast<grav::constant_type<real>>(softening));
}

/** A reused derivative buffer may still contain the previous stage’s acceleration. */
template <math::floating_point real> void clear_acceleration(vec3_soa<real> &acceleration)
{
    auto &[ax, ay, az] = acceleration;
    std::ranges::fill(ax, real{0});
    std::ranges::fill(ay, real{0});
    std::ranges::fill(az, real{0});
}

/** Force law shared by a pair, G / s³ for the squared softened separation s² > 0. */
template <math::floating_point real> real inverse_cube(real r2, real G)
{
    return G / (r2 * std::sqrt(r2));
}

/** Both bodies share G / (dx² + dy² + dz² + ε²)^(3/2). Zero separation needs softening. */
template <math::floating_point real> real pair_scale(real dx, real dy, real dz, real G, real eps2)
{
    const real r2 = math::vec::squared_magnitude(dx, dy, dz) + eps2;
    const bool singular = numeric::zero(r2);
    if (singular)
    {
        throw std::domain_error("Singular gravitational interaction");
    }
    return inverse_cube(r2, G);
}

/**
 * Apply every pair (i, j) with j > i. A tracer feels gravity without exerting it.
 *
 * The acceleration of body i stays in local variables until the row is done. In the array, the
 * compiler has to store it after every pair, because writing body j could overwrite it.
 */
template <math::floating_point real>
void accumulate_row(const vec3_soa<real> &positions, std::span<const real> masses, vec3_soa<real> &acceleration,
                    std::size_t i, grav::constant_type<real> G, grav::constant_type<real> eps2)
{
    using calc = grav::constant_type<real>;
    const auto &[x, y, z] = positions;
    auto &[ax, ay, az] = acceleration;
    const auto n = positions.size();
    const calc xi = x[i], yi = y[i], zi = z[i], mi = masses[i];
    real sum_x = ax[i], sum_y = ay[i], sum_z = az[i];
    for (std::size_t j = i + 1; j < n; ++j)
    {
        const calc dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
        const calc scale = pair_scale(dx, dy, dz, G, eps2);
        const calc ai = scale * masses[j], aj = scale * mi;
        sum_x += ai * dx;
        sum_y += ai * dy;
        sum_z += ai * dz;
        ax[j] -= aj * dx;
        ay[j] -= aj * dy;
        az[j] -= aj * dz;
    }
    ax[i] = sum_x;
    ay[i] = sum_y;
    az[i] = sum_z;
}

/**
 * Fewest bodies for which accumulate_softened_row() is used. Preparing the SIMD loop costs more
 * than it saves below this, so smaller systems keep accumulate_row() and its exact results.
 */
inline constexpr std::size_t min_softened_row_bodies = 8;

/**
 * Apply every pair (i, j) with j > i when ε² > 0.
 *
 * Softening keeps s² = |d|² + ε² above zero, so no pair can be singular. Without that check the
 * loop has no early exit, and the compiler can evaluate several pairs at once with SIMD.
 *
 * Body j receives one update per pass, in the same order as accumulate_row(). Body i receives
 * a sum over all j. Adding several lanes at once changes the order of that sum, and with it the
 * last bits of the result. The pragma permits this for the arithmetic written in the loop body.
 * It does not reach into squared_magnitude() or inverse_cube(), which keep strict evaluation.
 *
 * The sums are kept in the wider pair precision and rounded to `real` once, so float loses less
 * accuracy than it does with one rounding per pair.
 */
template <math::floating_point real>
void accumulate_softened_row(const vec3_soa<real> &positions, std::span<const real> masses,
                             vec3_soa<real> &acceleration, std::size_t i, grav::constant_type<real> G,
                             grav::constant_type<real> eps2)
{
    using calc = grav::constant_type<real>;
    const auto &[x, y, z] = positions;
    auto &[ax, ay, az] = acceleration;
    const auto n = positions.size();
    const calc xi = x[i], yi = y[i], zi = z[i], mi = masses[i];
    calc sum_x{}, sum_y{}, sum_z{};
    for (std::size_t j = i + 1; j < n; ++j)
    {
#pragma clang fp reassociate(on)
        const calc dx = x[j] - xi, dy = y[j] - yi, dz = z[j] - zi;
        const calc scale = inverse_cube(math::vec::squared_magnitude(dx, dy, dz) + eps2, G);
        const calc ai = scale * masses[j], aj = scale * mi;
        sum_x += ai * dx;
        sum_y += ai * dy;
        sum_z += ai * dz;
        ax[j] -= aj * dx;
        ay[j] -= aj * dy;
        az[j] -= aj * dz;
    }
    ax[i] += sum_x;
    ay[i] += sum_y;
    az[i] += sum_z;
}

/** Visit j > i so each unordered pair contributes once and self-interactions are skipped. */
template <math::floating_point real>
void accelerate_rows(const vec3_soa<real> &positions, std::span<const real> masses, vec3_soa<real> &acceleration,
                     grav::constant_type<real> G, real softening)
{
    check_storage(positions, masses, acceleration);
    const auto eps2 = checked_softening_squared(G, softening);
    check_sources(positions, masses);
    clear_acceleration(acceleration);
    if (eps2 > 0 && positions.size() >= min_softened_row_bodies)
    {
        for (std::size_t i = 0; i < positions.size(); ++i)
        {
            accumulate_softened_row(positions, masses, acceleration, i, G, eps2);
        }
        return;
    }
    for (std::size_t i = 0; i < positions.size(); ++i)
    {
        accumulate_row(positions, masses, acceleration, i, G, eps2);
    }
}

/** Bodies that accelerate_block() evaluates together. With fewer, the processor waits for each sum to finish. */
inline constexpr std::size_t block_bodies = 32;

/** Visit the pairs of body i again, now with the check for coincident bodies that accelerate_block() leaves out. */
template <math::floating_point real>
void check_separations(const vec3_soa<real> &positions, std::size_t i, grav::constant_type<real> G,
                       grav::constant_type<real> eps2)
{
    using calc = grav::constant_type<real>;
    const auto &[x, y, z] = positions;
    for (std::size_t j = 0; j < positions.size(); ++j)
    {
        if (j != i)
        {
            (void)pair_scale(calc{x[j]} - x[i], calc{y[j]} - y[i], calc{z[j]} - z[i], G, eps2);
        }
    }
}

/**
 * Compute the whole acceleration of the bodies [first, first + count), with count <= block_bodies.
 *
 * All bodies of the block feel body j at the same time, one per SIMD lane. Each of them still adds its
 * terms in index order, so every bit equals accumulate_row(). SIMD over j would change that order.
 *
 * Each pair is evaluated twice, once for either body. In return no block writes to the bodies of another
 * one, so blocks can run on different threads and the result does not depend on how many there are.
 *
 * Two bodies at the same place without softening make the sum NaN, so one check at the end is enough.
 */
template <math::floating_point real>
void accelerate_block(const vec3_soa<real> &positions, std::span<const real> masses, vec3_soa<real> &acceleration,
                      std::size_t first, std::size_t count, grav::constant_type<real> G, grav::constant_type<real> eps2)
{
    using calc = grav::constant_type<real>;
    const auto &[x, y, z] = positions;
    std::array<calc, block_bodies> xi, yi, zi;
    std::array<real, block_bodies> sum_x{}, sum_y{}, sum_z{};
    for (std::size_t k = 0; k < count; ++k)
    {
        xi[k] = x[first + k];
        yi[k] = y[first + k];
        zi[k] = z[first + k];
    }

    /* The root of a negative number has to report an error, which rules out SIMD. GCC, and Clang on Linux, use it
       only if they can see that ε² is not negative. The maximum changes nothing else. */
    const calc softening2 = std::max(eps2, calc{0});

    /* Body j pulls the bodies [begin, end) of the block. */
    const auto pull = [&](std::size_t j, std::size_t begin, std::size_t end) {
        const calc xj = x[j], yj = y[j], zj = z[j], mj = masses[j];
        for (std::size_t k = begin; k < end; ++k)
        {
            const calc dx = xj - xi[k], dy = yj - yi[k], dz = zj - zi[k];
            const calc scale = inverse_cube(math::vec::squared_magnitude(dx, dy, dz) + softening2, G) * mj;
            sum_x[k] += scale * dx;
            sum_y[k] += scale * dy;
            sum_z[k] += scale * dz;
        }
    };
    for (std::size_t j = 0; j < first; ++j)
    {
        pull(j, 0, count);
    }
    for (std::size_t k = 0; k < count; ++k)
    {
        /* A body of the block pulls the others, but not itself. */
        pull(first + k, 0, k);
        pull(first + k, k + 1, count);
    }
    for (std::size_t j = first + count; j < positions.size(); ++j)
    {
        pull(j, 0, count);
    }

    for (std::size_t k = 0; k < count; ++k)
    {
        const vec3<real> sum{sum_x[k], sum_y[k], sum_z[k]};
        acceleration.set(first + k, sum);
        if (!numeric::finite(sum))
        {
            check_separations(positions, first + k, G, eps2);
        }
    }
}

/**
 * Accelerate all bodies block by block. The threads share the blocks.
 *
 * `noinline` keeps this code away from accelerate_rows(). Next to it, systems of a few bodies get slower.
 */
template <math::floating_point real>
[[gnu::noinline]] void accelerate_blocks(const vec3_soa<real> &positions, std::span<const real> masses,
                                         vec3_soa<real> &acceleration, grav::constant_type<real> G, real softening,
                                         const astro::detail::thread_pool &threads)
{
    check_storage(positions, masses, acceleration);
    const auto eps2 = checked_softening_squared(G, softening);
    check_sources(positions, masses);
    threads.for_chunks(positions.size(), block_bodies, [&](std::size_t begin, std::size_t end) {
        accelerate_block(positions, masses, acceleration, begin, end - begin, G, eps2);
    });
}

/**
 * Whether blocks are faster than rows, which needs at least one full block. With softening on a single
 * thread, accumulate_softened_row() is faster, because it uses SIMD and evaluates each pair only once.
 */
[[nodiscard]] constexpr bool prefer_blocks(std::size_t bodies, bool softened, std::size_t threads) noexcept
{
    return bodies >= block_bodies && (!softened || threads > 1);
}
} // namespace detail

template <math::floating_point real>
void direct_acceleration(const vec3_soa<real> &positions, std::span<const real> masses, vec3_soa<real> &acceleration,
                         grav::constant_type<real> G, real softening, const astro::detail::thread_pool &threads)
{
    if (detail::prefer_blocks(positions.size(), softening > 0, threads.size()))
    {
        detail::accelerate_blocks(positions, masses, acceleration, G, softening, threads);
        return;
    }
    detail::accelerate_rows(positions, masses, acceleration, G, softening);
}
} // namespace astro::nbody
