#pragma once

#include "particle.h"

namespace astro::particle
{
    /** Reusable inputs, resolved against the destination batch at insertion. */
    struct cartesian_body
    {
        body_properties body;
        position_input position{};
        velocity_input velocity{};
    };

    template<typename P, typename V>
    concept cartesian_pair = coordinate_vector<P, dimensions::length> &&
                             coordinate_vector<V, dimensions::velocity> &&
                             astro::detail::same_size_vectors<P, V>;
}
