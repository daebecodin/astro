/** @file
 * Display a binary system using the default planar projection.
 */
#include "astro.h"
#include "plot.h"

/// Advance a circular binary for twenty simulation time units.
int main()
{
    auto sim = astro::make_sim(astro::presets::binary(), astro::fixed::leapfrog(.01));
    const auto history = sim.run(20, {.save_velocities = false});
    plots::trajectory::xy(history).show();
}
