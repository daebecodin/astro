/** @file
 * Energies of an eccentric binary, and how well Leapfrog conserves their sum.
 */
#include "astro.h"
#include "plot.h"

int main()
{
    using namespace astro;

    const auto stars = presets::binary({"A", .5}, {"B", .5}, {.semi_major_axis = 1, .eccentricity = .5});
    auto sim = make_sim(stars, fixed::leapfrog(.01));
    const auto history = sim.run(40, {.save = every_steps(4)});

    const plots::measurements measured(history);
    const auto energies = plots::group(
        "Energy", {measured.kinetic_energy(), measured.potential_energy(), measured.total_energy()});
    const auto top = plots::figure::xy().line(measured.time(), energies).title("Eccentric binary with Leapfrog");
    const auto error = plots::figure::xy().line(measured.time(), measured.energy_error()).title("").legend(false);
    plots::plotly::save(plots::matrix({{top}, {error}}).sharex(),
                        {.file = "measurements.html", .folder = "docs/plots", .window = {.hover = true}});
}
