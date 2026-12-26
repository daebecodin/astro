#pragma once

#include "math/concepts.h"

namespace astro
{
    template<math::arithmetic real>
    struct vec2
    {
        real x, y;
    };
}
