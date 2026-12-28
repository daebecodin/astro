/** @file
 * Convert a complete simulation state to other units.
 */
#pragma once

#include "core/simulation/simulation.h"
#include "io/namespaces.h"

#include <chrono>
#include <cstddef>

namespace io::detail
{
/**
 * Convert the particles together with the epoch and the softening.
 *
 * A file stores both as plain numbers in its own units. Converting only the particles would turn a
 * start at 3 years into 3 seconds, and a softening of 0.01 AU into 0.01 m.
 *
 * Throws std::invalid_argument if one side has no physical scale and the units differ.
 */
template <math::floating_point R>
[[nodiscard]] nbody::initial_conditions<R> convert_state(const nbody::initial_conditions<R> &state,
                                                         const astro::unit_system &target)
{
    const auto &[bodies, epoch, gravity] = state;
    const auto source = bodies.resolved_units();
    const auto &[length, mass, velocity] = source.conversion_to(target);
    if (source == target)
    {
        return state;
    }

    const std::chrono::duration<long double> elapsed{astro::resolve<long double>(epoch, source) * source.time.seconds};
    auto converted_gravity = gravity;
    converted_gravity.softening = length(astro::resolve<R>(gravity.softening, source));

    const auto &[positions, velocities] = bodies.initial_state();
    auto converted = particle::particle_batch<R>::restore(target, bodies.ids(), [&](std::size_t i) {
        return particle::particle<R>{bodies.names()[i], mass(bodies.masses()[i]), length(bodies.radii()[i]),
                                     length(positions.at(i)), velocity(velocities.at(i))};
    });
    return {std::move(converted), astro::resolve<R>(astro::time_input(elapsed), target), converted_gravity};
}
} // namespace io::detail
