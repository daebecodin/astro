#pragma once

#include "core/particle/particle_batch.h"

namespace astro::particle
{
namespace detail
{
/**
 * Choose a particle's mass in simulation units.
 *
 * Use the explicit mass, or else a gravitational parameter converted with m = GM / G, or
 * else zero. Zero describes a massless tracer, which feels gravity without producing any.
 * check_gravity_inputs() runs first and rejects a body that supplies both mass and GM.
 *
 * transform() converts a value that is present, or_else() tries the next source only
 * when the previous one is empty, and value_or() supplies the final default.
 */
template <math::floating_point Real> constexpr Real resolve_mass(const body_properties &body, const unit_system &scales)
{
    check_gravity_inputs(body);
    const auto from_mass = [&](const mass_input &mass) { return mass.resolve<Real>(scales); };
    const auto from_mu = [&](const gm_input &mu) { return mu.resolve_mass<Real>(scales); };
    return body.mass.transform(from_mass)
        .or_else([&] { return body.mu.transform(from_mu); })
        .value_or(Real{0});
}
} // namespace detail

/** Validate before computing any orbits or moving the current primary. */
template <math::floating_point real> particle<real> particle_batch<real>::resolve(const body_properties &body) const
{
    const auto scales = resolved_units();
    const auto mass = detail::resolve_mass<real>(body, scales);
    const auto radius = body.radius.resolve<real>(scales);
    if (!math::physical::valid_mass(mass) || !math::physical::valid_radius(radius))
    {
        throw std::invalid_argument("Mass and radius must be finite and nonnegative");
    }
    return {body.name, mass, radius};
}

template <math::floating_point real>
template <typename P, typename V>
    requires cartesian_pair<P, V>
particle<real> particle_batch<real>::resolve(const body_properties &body, const P &position, const V &velocity) const
{
    auto result = resolve(body);
    const auto scales = resolved_units();
    result.position = astro::detail::resolve_vector<real>(position, scales);
    result.velocity = astro::detail::resolve_vector<real>(velocity, scales);
    return result;
}

template <math::floating_point real> particle<real> particle_batch<real>::resolve(const cartesian_body &input) const
{
    const auto &[body, position, velocity] = input;
    auto result = resolve(body);
    const auto scales = resolved_units();
    result.position = position.resolve<real>(scales);
    result.velocity = velocity.resolve<real>(scales);
    return result;
}

template <math::floating_point real>
template <typename P, typename V>
    requires cartesian_pair<P, V>
particle_id particle_batch<real>::add(const body_properties &body, const P &position, const V &velocity)
{
    return add(resolve(body, position, velocity));
}

template <math::floating_point real>
template <typename P, typename V>
    requires cartesian_pair<P, V>
particle_id particle_batch<real>::set_primary(const body_properties &body, const P &position, const V &velocity)
{
    return set_primary(resolve(body, position, velocity));
}

template <math::floating_point real>
template <std::same_as<cartesian_body> Input>
particle_id particle_batch<real>::add(const Input &input)
{
    return add(resolve(input));
}

template <math::floating_point real>
template <std::same_as<cartesian_body> Input>
particle_id particle_batch<real>::set_primary(const Input &input)
{
    return set_primary(resolve(input));
}

template <math::floating_point real>
std::vector<particle_id> particle_batch<real>::add(std::span<const cartesian_body> bodies)
{
    return add_many(bodies.size(), [&](auto i) { return add(bodies[i]); });
}
} // namespace astro::particle
