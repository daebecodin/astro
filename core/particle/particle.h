#pragma once

#include "math/concepts.h"
#include "core/units/quantity/quantity_input.h"
#include "core/physics/orbit/orbit.h"
#include "math/vector/vec3.h"

#include <optional>
#include <string>

namespace astro::particle
{
    /** Supply mass or GM. Omit both for a tracer. Raw values use the destination batch's units. */
    struct body_properties
    {
        std::string name;
        std::optional<mass_input> mass{};
        length_input radius{};
        std::optional<gm_input> mu{};
    };

    /** Input only. The batch stores the resolved Cartesian state. */
    template<math::floating_point real = double>
    struct orbital_body
    {
        body_properties body;
        math::orbit::orbital_input<real> orbit;
    };

    /** Initial physical properties of one particle. */
    template<math::floating_point real = double>
    struct particle
    {
        std::string name;       /**< User-defined particle name. */
        real mass {};           /**< Gravitational mass. */
        real radius {};         /**< Physical radius. */
        vec3<real> position {}; /**< Initial Cartesian position. */
        vec3<real> velocity {}; /**< Initial Cartesian velocity. */
    };
}
