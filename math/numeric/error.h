/** @file */
#pragma once

#include "math/concepts.h"
#include "math/throw_if.h"

#include "math/vector/vec.h"
#include "math/vector/vec_arithmetic.h"
#include "math/numeric/numerical.h"

#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>

namespace astro::math::error
{
/** Absolute error, |value − reference|. */
template <math::floating_point real> constexpr real absolute_error(real value, real reference)
{
    return numeric::absolute_value(value - reference);
}

/** Euclidean distance between the two vectors, or NaN if either one has a NaN. */
template <math::floating_point real> constexpr real absolute_error(const vec3<real> &value, const vec3<real> &reference)
{
    return vec::detail::nan_safe_magnitude(value - reference);
}

/** Both tolerances must be finite and nonnegative, with at least one positive. */
template <math::floating_point real> constexpr bool valid_tolerances(real atol, real rtol)
{
    return numeric::nonnegative_finite(atol) && numeric::nonnegative_finite(rtol) &&
           (numeric::positive(atol) || numeric::positive(rtol));
}

/** Reject invalid settings before an error estimate or configuration update. */
template <math::floating_point real> constexpr void check_tolerances(real atol, real rtol)
{
    throw_if(!valid_tolerances(atol, rtol), "Error tolerances must be finite, nonnegative and not both zero");
}

namespace detail
{
/** All three states must cover the same components. */
constexpr bool matching_state_sizes(std::size_t initial, std::size_t high, std::size_t low)
{
    return numeric::matching_sizes(initial, high) && numeric::matching_sizes(initial, low);
}

template <math::floating_point real> constexpr real checked_error_scale(real initial, real high, real atol, real rtol)
{
    real magnitude{std::max(numeric::absolute_value(initial), numeric::absolute_value(high))};
    real scale{atol + rtol * magnitude};
    throw_if<std::domain_error>(!numeric::positive_finite(scale), "Error scale must be finite and positive");
    return scale;
}

/** Use validated tolerances and reject a zero or non-finite error scale. */
template <math::floating_point real>
constexpr real scaled_component_error(real initial, real high, real low, real atol, real rtol)
{
    const real scale = checked_error_scale(initial, high, atol, rtol);

    real error{absolute_error(high, low) / scale};
    throw_if<std::domain_error>(!numeric::finite(error), "Embedded error must be finite");

    return error;
}
} // namespace detail

/**
 * Largest scaled error over all entries, |high − low| / (atol + rtol × max(|initial|, |high|)).
 *
 * The three states must have the same length. The scale must be positive and finite, even when both
 * estimates agree.
 */
template <math::floating_point real>
constexpr real scaled_embedded_error(std::span<const real> initial, std::span<const real> high,
                                     std::span<const real> low, real atol, real rtol)
{
    throw_if(!detail::matching_state_sizes(initial.size(), high.size(), low.size()),
             "Embedded solution states must have matching sizes");

    check_tolerances(atol, rtol);

    real maximum_error{};
    for (std::size_t i = 0; i < initial.size(); ++i)
    {
        real error{detail::scaled_component_error(initial[i], high[i], low[i], atol, rtol)};
        maximum_error = std::max(maximum_error, error);
    }

    return maximum_error;
}
} // namespace astro::math::error
