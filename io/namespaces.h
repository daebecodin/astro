/** @file
 * Short names for the Astro namespaces that reports and file formats use most. `io::nbody` is `astro::nbody`.
 */
#pragma once

/* An alias needs a namespace that already exists. Opening it empty avoids including any headers. */
namespace astro::math
{
}
namespace astro::nbody
{
}
namespace astro::ode
{
}
namespace astro::particle
{
}

namespace io
{
namespace math = astro::math;
namespace nbody = astro::nbody;
namespace ode = astro::ode;
namespace particle = astro::particle;
} // namespace io
