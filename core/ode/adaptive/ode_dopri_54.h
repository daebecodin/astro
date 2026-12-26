#pragma once

#include "core/ode/base/ode_embedded.h"
#include "core/ode/util/ode_rk.h"
#include "core/ode/util/ode_erk.h"
#include "core/ode/util/coefficients/dopri_54.h"

namespace astro::ode
{
    /** Dormand–Prince 5(4) uses the fourth-order estimate to check the fifth-order solution. */
    template<math::floating_point real = double>
    class ode_dopri54 : public ode_embedded<ode_dopri54<real>, real>,
                       private ode_rk<real, 7>,
                       private ode_erk<real>
    {
        using base_type = ode_embedded<ode_dopri54<real>, real>;
        friend base_type;

        public:
            explicit ode_dopri54(real dt);

        private:
            using coefficient_type = coefficients::dopri54<real>;
    };
}

#include "ode_dopri_54.tpp"
