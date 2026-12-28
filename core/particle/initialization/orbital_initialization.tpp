#pragma once

#include "core/particle/particle_batch.h"
#include "core/physics/gravity/grav.h"
#include "core/physics/mechanics/mechanics.h"
#include "math/throw_if.h"
#include "math/vector/vec_arithmetic.h"
#include "units/quantity/quantity_input.h"

#include <cmath>
#include <limits>
#include <tuple>

namespace astro::particle
{
namespace detail
{
template <math::floating_point real> void check_primary(real mass)
{
    throw_if(!math::physical::valid_primary_mass(mass), "Primary requires a positive finite mass");
}

/** Preserve recovered geometry, including parabolas, in the destination units. */
template <math::floating_point real, math::floating_point R>
auto relative_state(const physical_orbital_elements<R> &orbit, real mu, const unit_system &scales)
{
    const auto p = scales.convert<real>(orbit.semi_latus_rectum);
    return astro::detail::recovered_state(orbit, p, mu);
}

/** Convert the relative orbit using the combined gravitational parameter. */
template <math::floating_point real, typename Axis>
auto relative_state(const math::orbit::orbital_elements<real, Axis> &orbit, real mu, const unit_system &scales)
{
    const auto &[semi_major_axis, eccentricity, inclination, ascending_node, periapsis, true_anomaly, period] = orbit;
    const auto length = astro::resolve<real>(semi_major_axis, scales);
    const auto axis = astro::detail::resolve_axis(length, period, mu, scales);
    return math::orbit::keplerian_to_cartesian(axis, eccentricity, static_cast<real>(inclination),
                                               static_cast<real>(ascending_node), static_cast<real>(periapsis),
                                               static_cast<real>(true_anomaly), mu);
}

/** Relative position and velocity of two bodies with masses M and m, using μ = G(M + m). */
template <math::floating_point real>
auto relative_state(const auto &orbit, real M, real m, const unit_system &scales)
{
    const auto G = scales.G<math::grav::constant_type<real>>();
    return relative_state(orbit, math::grav::gravitational_parameter(M, m, G), scales);
}
} // namespace detail

template <math::floating_point real> particle_id particle_batch<real>::set_primary(particle_id id)
{
    detail::check_primary(masses_[slot_for(id)]);
    primary_ = id;
    return id;
}

template <math::floating_point real> particle_id particle_batch<real>::set_primary(const body_properties &body)
{
    return set_primary(resolve(body));
}

/** Only the reference for future additions changes. Existing bodies remain in place. */
template <math::floating_point real>
template <std::same_as<particle<real>> body_type>
particle_id particle_batch<real>::set_primary(const body_type &body)
{
    detail::check_primary(body.mass);
    primary_ = add(body);
    return *primary_;
}

template <math::floating_point real>
template <typename Axis>
particle_id particle_batch<real>::add(const body_properties &body,
                                      const math::orbit::orbital_elements<real, Axis> &orbit)
{
    return add(required_primary(), body, orbit);
}

/** Convert the relative orbit, then add the motion of the primary. */
template <math::floating_point real>
template <typename Orbit>
auto particle_batch<real>::orbital_state(particle_id primary, real mass, const Orbit &orbit) const
{
    const auto slot = slot_for(primary);
    detail::check_primary(masses_[slot]);
    const auto [position, velocity] = detail::relative_state(orbit, masses_[slot], mass, resolved_units());

    const auto &[pos, vel] = initial_state_;
    return std::pair{position + pos.at(slot), velocity + vel.at(slot)};
}

template <math::floating_point real>
template <typename Axis>
particle_id particle_batch<real>::add(particle_id primary, const body_properties &body,
                                      const math::orbit::orbital_elements<real, Axis> &orbit)
{
    return add_orbit(primary, body, orbit);
}

template <math::floating_point real>
template <math::floating_point R>
particle_id particle_batch<real>::add(const body_properties &body, const physical_orbital_elements<R> &orbit)
{
    return add_orbit(required_primary(), body, orbit);
}

template <math::floating_point real>
template <math::floating_point R>
particle_id particle_batch<real>::add(particle_id primary, const body_properties &body,
                                      const physical_orbital_elements<R> &orbit)
{
    return add_orbit(primary, body, orbit);
}

template <math::floating_point real>
template <typename Orbit>
particle_id particle_batch<real>::add_orbit(particle_id primary, const body_properties &body, const Orbit &orbit)
{
    auto result = resolve(body);
    std::tie(result.position, result.velocity) = orbital_state(primary, result.mass, orbit);
    return add(result);
}

/** Initialize a pair at rest about its own barycenter. Leave the default primary alone. */
template <math::floating_point real>
template <typename Axis>
std::pair<particle_id, particle_id> particle_batch<real>::add_binary(
    const body_properties &first, const body_properties &second, const math::orbit::orbital_elements<real, Axis> &orbit)
{
    auto a = resolve(first);
    auto b = resolve(second);
    const auto [position, velocity] = detail::relative_state(orbit, a.mass, b.mass, resolved_units());

    std::tie(a.position, b.position) = math::mech::barycentric_pair(position, a.mass, b.mass);
    std::tie(a.velocity, b.velocity) = math::mech::barycentric_pair(velocity, a.mass, b.mass);
    return insert_group([&] { return std::pair{add(a), add(b)}; });
}

/** Subtract the barycenter and bulk velocity without pinning any particle. */
template <math::floating_point real> void particle_batch<real>::shift_to_barycentric_frame()
{
    auto &[pos, vel] = initial_state_;
    const auto center = math::mech::center_of_mass(masses(), pos);
    const auto drift = math::mech::center_of_mass_velocity(masses(), vel);
    for (std::size_t i = 0; i < size(); ++i)
    {
        pos.set(i, pos.at(i) - center);
        vel.set(i, vel.at(i) - drift);
    }
}
} // namespace astro::particle
