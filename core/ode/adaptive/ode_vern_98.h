#pragma once

#include "core/ode/base/ode_embedded.h"
#include "core/ode/util/coefficients/vern_98.h"
#include "core/ode/util/ode_erk.h"
#include "core/ode/util/ode_rk.h"

namespace astro::ode
{
/** Verner 9(8) embedded Runge–Kutta pair. */
template <math::floating_point real = double>
class ode_vern98 : public ode_embedded<ode_vern98<real>, real>, private ode_rk<real, 16>, private ode_erk<real>
{
    using base_type = ode_embedded<ode_vern98<real>, real>;
    friend base_type;

  public:
    explicit ode_vern98(real dt);

  private:
    using coefficient_type = coefficients::vern98<real>;
};
} // namespace astro::ode

#include "ode_vern_98.tpp"
