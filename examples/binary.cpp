/** @file
 * Display a binary system using the default planar projection.
 */
#include "astro.h"
#include "plot.h"

/// Advance a circular binary for twenty simulation time units.
int main()
{
    auto sim = astro::make_simulation<astro::fixed::leapfrog>(astro::presets::binary(), .01);
    plots::system(sim, 20);
}
