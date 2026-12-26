#pragma once

#include "core/ode/base/ode_embedded.h"
#include "core/ode/util/ode_rk.h"
#include "core/ode/util/ode_erk.h"
#include "core/ode/util/coefficients/vern_65.h"

namespace astro::ode
{
    /** Verner 6(5) embedded Runge–Kutta pair. */
    template<math::floating_point real = double>
    class ode_vern65 : public ode_embedded<ode_vern65<real>, real>,
                      private ode_rk<real, 9>,
                      private ode_erk<real>
    {
        using base_type = ode_embedded<ode_vern65<real>, real>;
        friend base_type;

        public:
            explicit ode_vern65(real dt);

        private:
            using coefficient_type = coefficients::vern65<real>;
    };
}

#include "ode_vern_65.tpp"
