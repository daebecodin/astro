/** @file */
#pragma once

#include "core/physics/physical_validation.h"
#include "particle.h"
#include "math/throw_if.h"

namespace astro::particle
{
/** An explicitly supplied zero mass still conflicts with a second source. */
constexpr void check_gravity_inputs(const body_properties &body)
{
    throw_if(body.mass && body.mu, "Supply either mass or GM for a body");
}

/** Require finite coordinates and finite, nonnegative mass and radius. */
template <math::floating_point real> [[nodiscard]] constexpr bool valid_particle(const particle<real> &body) noexcept
{
    return math::physical::valid_mass(body.mass) && math::physical::valid_radius(body.radius) &&
           numeric::finite(body.position) && numeric::finite(body.velocity);
}
} // namespace astro::particle
