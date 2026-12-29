/** @file
 * Two suns on an eccentric orbit, played in a loop of ten seconds.
 */
#include "astro.h"
#include "plot.h"

int main()
{
    using namespace astro;

    const auto stars = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(.6)},
                                       {.semi_major_axis = au(2), .eccentricity = .4}, units::astronomical);
    auto sim = make_sim(stars, adaptive::vern98({.dt = days(1), .rtol = 1e-10}));
    const auto history = sim.run(years(4.5), {.save = every(days(5))});

    const auto orbit = plots::trajectory::xy(history).title("Binary star").animate();
    plots::plotly::save(orbit, {.file = "binary.html", .folder = "docs/plots", .window = {.playback = true}});
}
