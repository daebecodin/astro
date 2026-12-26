#pragma once

#include "core/system/system_config.h"

namespace astro::nbody
{
    /** The epoch belongs to this run. The system settings are resolved at batch construction. */
    template<math::floating_point R = double>
    struct simulation_options
    {
        time_input initial_time{0};
        system_options<R> system{};
    };
}
