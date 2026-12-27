#pragma once

#include "core/physics/gravity/grav.h"
#include "core/settings.h"
#include "math/concepts.h"
#include "math/numeric/numerical.h"
#include "units/quantity/quantity_input.h"

namespace astro::nbody
{
enum class gravity_solver
{
    direct,
    barnes_hut
};

/** User choices independent of the particle unit system. */
template <math::floating_point real = double> struct system_options
{
    /** Raw values use batch length units. Tagged lengths resolve once at construction. */
    length_input softening{};
    gravity_solver gravity = gravity_solver::direct;
    real opening_angle = settings::default_opening_angle<real>;

    /** Subtract the initial center-of-mass position and velocity once. */
    bool shift_to_barycentric_frame = false;
};

/** Gravity parameters in the simulation's unit system. */
template <math::floating_point real = double> struct system_config
{
    /** Gravitational constant in the selected unit system. */
    math::grav::constant_type<real> G{math::grav::G};

    /** Gravitational softening length. */
    real softening{};

    gravity_solver gravity = gravity_solver::direct;
    real opening_angle = settings::default_opening_angle<real>;

    /** Two configurations match only if every setting is exactly equal, with no roundoff tolerance. */
    bool operator==(const system_config &) const = default;
};

/** Require finite G > 0 and finite nonnegative softening and opening angle. */
template <math::floating_point real> [[nodiscard]] constexpr bool valid_config(const system_config<real> &config)
{
    const auto &[G, softening, gravity, angle] = config;

    const bool valid_G = numeric::positive_finite(G);
    const bool valid_softening = numeric::nonnegative_finite(softening);

    const bool known_solver = gravity == gravity_solver::direct || gravity == gravity_solver::barnes_hut;
    const bool valid_angle = numeric::nonnegative_finite(angle);
    return valid_G && valid_softening && known_solver && valid_angle;
}
} // namespace astro::nbody
