/** @file
 * Export a binary orbit as a PNG without opening a window.
 */
#include "astro.h"
#include "plot.h"

/// Save the full XY trajectory in the output directory.
int main()
{
    auto sim = astro::make_sim(astro::presets::binary(), astro::fixed::leapfrog(.01));
    const auto history = sim.run(20, {.save_velocities = false});
    plots::plotly::save(plots::trajectory::xy(history), {.file = "binary", .folder = "output"});
}
