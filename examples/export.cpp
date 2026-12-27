/** @file
 * Export a binary orbit as a PNG without opening a window.
 */
#include "astro.h"
#include "plot.h"

/// Save the full XY trajectory in the output directory.
int main()
{
    auto sim = astro::make_simulation<astro::fixed::leapfrog>(astro::presets::binary(), .01);
    const auto history = sim.run(20);
    auto figure = plots::trajectory::xy(history);
    plots::save(figure, "binary.png", "output");
}
