/** @file
 * Inspect Cartesian particle states and their stable identifiers.
 */
#pragma once

#include "../format.h"
#include "core/simulation/simulation.h"
#include "io/namespaces.h"

namespace io
{
namespace detail
{
/// Emit one Cartesian row, omitting unavailable velocity components.
inline void row(const format &fmt, particle::particle_id id, std::string_view name, std::string_view mass,
                const auto &position, const auto &velocity)
{
    const auto [key] = id;
    const auto &[x, y, z] = position;
    auto &out = fmt.stream();
    std::print(out, "{:<6} {:<14} {:>14} {:>14} {:>14} {:>14}", key, name, mass, fmt.number(x), fmt.number(y),
               fmt.number(z));
    if (velocity)
    {
        const auto &[vx, vy, vz] = *velocity;
        std::print(out, " {:>14} {:>14} {:>14}", fmt.number(vx), fmt.number(vy), fmt.number(vz));
    }
    std::println(out, "");
}

/// Label the columns present in this state.
inline void columns(std::ostream &out, bool velocities)
{
    std::println(out, "{:<6} {:<14} {:>14} {:>14} {:>14} {:>14}{}", "ID", "Name", "Mass", "X", "Y", "Z",
                 velocities ? "             VX             VY             VZ" : "");
}
} // namespace detail

/// Print the initial particle state in batch units.
template <class R> void print(const particle::particle_batch<R> &bodies, format fmt = {})
{
    auto &out = fmt.stream();
    detail::heading(out, "Initial conditions");
    const auto scales = bodies.resolved_units();
    const auto &[length, mass, time, mode] = scales;
    std::println(out, "Particles           {}\nG                   {}\nUnits               {} {} {}", bodies.size(),
                 fmt.number(scales.template G<R>()), length.symbol, mass.symbol, time.symbol);
    detail::columns(out, true);
    const auto &[positions, velocities] = bodies.initial_state();
    const auto ids = bodies.ids();
    const auto names = bodies.names();
    const auto masses = bodies.masses();
    for (std::size_t i = 0; i < ids.size(); ++i)
    {
        detail::row(fmt, ids[i], names[i], fmt.number(masses[i]), positions.at(i), std::optional{velocities.at(i)});
    }
}

/// Include the restart epoch alongside the saved particles.
template <class R> void print(const nbody::initial_conditions<R> &state, format fmt = {})
{
    const auto &[particles, epoch, gravity] = state;
    std::println(fmt.stream(), "Epoch               {}",
                 fmt.number(astro::resolve<R>(epoch, particles.resolved_units())));
    print(particles, fmt);
}
} // namespace io
