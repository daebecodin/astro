#pragma once

#include "ode_vern_98.h"

namespace astro::ode
{
template <math::floating_point real> ode_vern98<real>::ode_vern98(real dt) : base_type("Vern98", "Verner 9(8)", dt)
{
}
} // namespace astro::ode
