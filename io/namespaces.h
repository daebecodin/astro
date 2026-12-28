/** @file
 * Short names for the Astro namespaces that the reports and file formats use most.
 * They are the same namespaces, so `io::nbody` and `astro::nbody` name the same types.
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
