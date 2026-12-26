/** @file */
#pragma once

#include "particle.h"
#include "core/physics/physical_validation.h"

namespace astro::particle
{
    /** An explicitly supplied zero mass still conflicts with a second source. */
    constexpr void check_gravity_inputs(const body_properties& body)
    {
        if (body.mass && body.mu)
            throw std::invalid_argument("Supply either mass or GM for a body");
    }

    /** Require finite coordinates and finite, nonnegative mass and radius. */
    template<math::floating_point real>
    [[nodiscard]] constexpr bool valid_particle(const particle<real>& body) noexcept
    {
        const auto& [name, mass, radius, position, velocity] = body;
        return math::physical::valid_mass(mass)
            && math::physical::valid_radius(radius)
            && numeric::finite(position)
            && numeric::finite(velocity);
    }
}
