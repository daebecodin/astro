/** @file
 * Play two projections of the same inclined binary on one clock.
 */
#include "astro.h"
#include "plot.h"

/// Integrate once and share the recording between both panes.
int main()
{
    using namespace astro;
    const auto binary = presets::binary(
        {"A", .5},
        {"B", .5},
        {.semi_major_axis = 1, .eccentricity = .3, .inclination = .5}
    );

    auto sim = make_sim(binary, fixed::leapfrog(.01));

    const auto history = sim.run(20, {.save_velocities = false});

    const auto xy = plots::trajectory::xy(history);
    const auto xyz = plots::trajectory::xyz(history);

    plots::matrix({xy, xyz}).animate().legend().show({.playback = true, .toolbar = true, .hover = true});
}
