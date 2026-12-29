/** @file
 * Short names for the Astro namespaces that the plot adapters use most.
 * They are the same namespaces, so `plots::nbody` and `astro::nbody` name the same types.
 */
#pragma once

/* An alias needs a namespace that already exists. Opening it empty avoids including any headers. */
namespace astro::analysis
{
}
namespace astro::math
{
}
namespace astro::nbody
{
}
namespace astro::numeric
{
}
namespace astro::particle
{
}

namespace plots
{
namespace analysis = astro::analysis;
namespace math = astro::math;
namespace nbody = astro::nbody;
namespace numeric = astro::numeric;
namespace particle = astro::particle;
} // namespace plots
