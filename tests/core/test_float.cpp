/** @file
 * Build every member of the main classes for `float`.
 *
 * Most rules are tested in `double` only, because the number type cannot change them. A member that no
 * `float` test calls would then never be compiled for `float`. These lines make the compiler build them all,
 * so there is nothing to run here.
 *
 * This reaches classes only. A function template that no class uses still needs one test in `float`.
 */
#include "core/ode/ode.h"
#include "core/simulation/simulation.h"

namespace astro
{
template class particle::particle_batch<float>;
template class nbody::system<float>;
template class nbody::barnes_hut<float>;
template class nbody::trajectory<float>;
template class nbody::recorder<float>;
template class nbody::simulation<float, ode::ode_rk4<float>>;
template class nbody::simulation<float, ode::ode_gr15<float>>;
} // namespace astro

namespace astro::ode
{
template class ode_euler<float>;
template class ode_euler_cromer<float>;
template class ode_leapfrog<float>;
template class ode_rk4<float>;
template class ode_adams_bashforth<float>;
template class ode_whfast<float>;
template class ode_rkf45<float>;
template class ode_dopri54<float>;
template class ode_rkf78<float>;
template class ode_vern65<float>;
template class ode_vern98<float>;
template class ode_gr15<float>;

/* A solver does not build the members it inherits. The base code is the same for every solver, so one
 * solver of each kind is enough. */
template class ode_base<ode_euler<float>, float>;
template class ode_fixed<ode_euler<float>, float>;
template class ode_base<ode_gr15<float>, float>;
template class ode_adaptive<ode_gr15<float>, float>;
} // namespace astro::ode
