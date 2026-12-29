/** @file
 * The Sun and its four inner planets for two years.
 */
#include "astro.h"
#include "plot.h"

int main()
{
    using namespace astro;
    namespace body = presets::bodies;
    namespace orbit = presets::orbits;

    particle_batch bodies(units::astronomical, body::sun);
    bodies.add(body::mercury, orbit::mercury);
    bodies.add(body::venus, orbit::venus);
    bodies.add(body::earth, orbit::earth);
    bodies.add(body::mars, orbit::mars);

    auto sim = make_sim(bodies, adaptive::vern98({.dt = days(1), .rtol = 1e-10}));
    const auto history = sim.run(years(2), {.save = every(days(3))});

    const auto fig = plots::trajectory::xyz(history).title("Inner planets").animate();
    plots::plotly::save(fig, {.file = "inner_planets.html", .folder = "docs/plots", .window = {.playback = true}});
}
