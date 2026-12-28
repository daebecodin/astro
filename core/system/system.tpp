#pragma once

#include "core/system/gravity/direct_gravity.h"
#include "system.h"
#include "math/throw_if.h"

#include <algorithm>
#include <utility>

namespace astro::nbody
{
namespace detail
{
template <math::floating_point real>
system_config<real> resolve_config(const particle::particle_batch<real> &particles, const system_options<real> &options)
{
    throw_if(is_empty(particles), "Empty particle batch");

    const auto units = particles.resolved_units();
    system_config<real> config{units.template G<math::grav::constant_type<real>>(),
                               options.softening.template resolve<real>(units), options.gravity, options.opening_angle};
    throw_if(!valid_config(config), "Invalid system configuration");
    return config;
}

/** Shift before taking ownership so an undefined barycenter leaves the batch intact. */
template <math::floating_point real>
particle::particle_batch<real> prepare_particles(particle::particle_batch<real> &particles,
                                                 const system_options<real> &options)
{
    if (options.shift_to_barycentric_frame)
    {
        particles.shift_to_barycentric_frame();
    }

    return std::move(particles);
}
} // namespace detail

template <math::floating_point real>
system<real>::system(particle::particle_batch<real> &&particles, system_options<real> options)
    : config_{detail::resolve_config(particles, options)}, particles_{detail::prepare_particles(particles, options)}
{
}

/** Validate before taking ownership so a failed call preserves all particle storage. */
template <math::floating_point real>
std::shared_ptr<const system<real>> make_system(particle::particle_batch<real> &particles, system_options<real> options)
{
    return std::make_shared<const system<real>>(std::move(particles), options);
}

/**
 * Newtonian gravity here has no explicit time dependence. Each stage supplies its own
 * positions and velocities, while masses and force settings come from the system.
 */
template <math::floating_point real>
void system<real>::operator()(real, const ode::state<real> &state, ode::derivative<real> &out, barnes_hut<real> &tree,
                              const astro::detail::thread_pool &threads) const
{
    const bool compatible =
        valid_size(state) && valid_size(out) && state.size() == particles_.size() && out.size() == state.size();
    throw_if(!compatible, "Incompatible system dimensions");

    const auto &[pos, vel] = state;
    auto &[drdt, dvdt] = out;

    /* The sizes match, so a plain copy is enough. A vector assignment would check the storage again. */
    const auto copy = [](const auto &from, auto &to) { std::ranges::copy(from, to.begin()); };
    math::detail::for_each_axis(copy, vel, drdt);

    const auto masses = particles_.masses();
    if (config_.gravity == gravity_solver::barnes_hut)
    {
        tree(pos, masses, dvdt, config_.G, config_.softening, config_.opening_angle, threads);
    }
    else
    {
        direct_acceleration(pos, masses, dvdt, config_.G, config_.softening, threads);
    }
}
} // namespace astro::nbody
