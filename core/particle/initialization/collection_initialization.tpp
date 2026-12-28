#pragma once

#include "core/particle/particle_batch.h"
#include "math/throw_if.h"

namespace astro::particle
{
/** Insert several particles together. A failure removes them again and takes back their IDs. */
template <math::floating_point real> auto particle_batch<real>::insert_group(auto insert)
{
    const auto count = size();
    const auto next_id = next_id_;
    return astro::detail::cleanup_on_failure(insert, [&] {
        truncate(count);
        next_id_ = next_id;
    });
}

/** Reserve once for the batch and return IDs in the same order as the inputs. */
template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add_many(std::size_t count, auto insert)
{
    throw_if<std::length_error>(count > ids_.max_size() - size(), "Particle batch capacity exceeded");
    reserve(size() + count);
    return insert_group([&] {
        std::vector<particle_id> ids;
        ids.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
        {
            ids.push_back(insert(i));
        }
        return ids;
    });
}

template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add(std::span<const particle<real>> bodies)
{
    return add_many(bodies.size(), [&](auto i) { return add(bodies[i]); });
}

template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add(std::span<const orbital_body<real>> bodies)
{
    return add(required_primary(), bodies);
}

template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add(particle_id primary, std::span<const orbital_body<real>> bodies)
{
    return add_many(bodies.size(), [&](auto i) {
        const auto &[body, orbit] = bodies[i];
        return add(primary, body, orbit);
    });
}

template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add(particle_id primary, std::span<const body_properties> bodies,
                                                   std::span<const math::orbit::orbital_input<real>> orbits)
{
    throw_if(bodies.size() != orbits.size(), "Each body requires one orbit");
    return add_many(bodies.size(), [&](auto i) { return add(primary, bodies[i], orbits[i]); });
}
} // namespace astro::particle
