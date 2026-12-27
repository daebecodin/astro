/** @file
 * Numerical settings shared by several parts of the library. Change them here and nowhere else.
 *
 * Every value is `inline constexpr` at namespace scope. A plain `constexpr` variable has internal
 * linkage, so each source file would get its own copy. Adding `inline` gives it external linkage,
 * so the whole program shares one definition that is still usable at compile time.
 *
 * A constant used by a single component stays beside that component, for example kepler_limits
 * or the step_limits of an adaptive solver. Physical constants are in units/constants.h.
 */
#pragma once

#include "math/concepts.h"

#include <cstddef>

namespace astro::settings
{
/**
 * Default Barnes–Hut opening angle θ, a dimensionless ratio of cell size to distance.
 * A cell closer than size / θ is opened. Smaller values are slower and more accurate.
 */
template <math::floating_point real> inline constexpr real default_opening_angle{0.5};

/**
 * Most rows collected before a batch is stored, for recorded frames and solver diagnostics.
 * It is also the chunk length of the HDF5 diagnostics.
 */
inline constexpr std::size_t max_batch_rows = 4096;

/** Memory one recorded batch may use, 8 MiB. Large systems reach it before max_batch_rows. */
inline constexpr std::size_t max_batch_bytes = 8 * 1024 * 1024;

/**
 * Rounding allowances, each a multiple of machine epsilon for numeric::roundoff().
 *
 * Equal numbers here do not make two allowances the same setting. Each one covers the rounding
 * of a different calculation, so they are listed together but can be changed separately.
 */
namespace rounding
{
inline constexpr int sample_time = 4;  /**< Merge an output time with the end of its interval. */
inline constexpr int same_epoch = 8;   /**< Match the times of two separate recordings. */
inline constexpr int kepler = 8;       /**< Residual of the converged Kepler equation. */
inline constexpr int radau = 16;       /**< Last correction of the converged Gauss–Radau step. */
inline constexpr int orbit_size = 16;  /**< Agreement between a given axis and period. */
inline constexpr int orbit_shape = 32; /**< Treat an eccentricity or inclination as zero. */
inline constexpr int timestep = 100;   /**< Reach the end of an integration, as in SUNDIALS. */
} // namespace rounding
} // namespace astro::settings
