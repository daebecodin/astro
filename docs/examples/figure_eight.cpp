/** @file
 * Three equal masses that chase each other along one figure eight.
 * Initial conditions from Chenciner and Montgomery, Figure 1.
 */
#include "astro.h"
#include "plot.h"

int main()
{
    using namespace astro;

    particle_batch bodies(units::normalized());
    bodies.add({"A", 1, 0, {.97000436, -.24308753, 0}, {.466203685, .43236573, 0}});
    bodies.add({"B", 1, 0, {-.97000436, .24308753, 0}, {.466203685, .43236573, 0}});
    bodies.add({"C", 1, 0, {0, 0, 0}, {-.93240737, -.86473146, 0}});
    const auto system = make_system(bodies);

    auto precise = make_sim(system, adaptive::vern98({.dt = .01, .rtol = 1e-12, .atol = 1e-14}));
    const auto orbit = precise.run(6.32591398, {.save = every(.02)}); // one period
    plots::plotly::save(plots::trajectory::xy(orbit).title("Figure eight").animate(),
                        {.file = "figure_eight.html", .folder = "docs/plots", .window = {.playback = true}});

    auto leapfrog = make_sim(system, fixed::leapfrog(.01));
    auto rk4 = make_sim(system, fixed::rk4(.02)); // the same number of force evaluations
    const run_options options{.save = every_steps(230)};
    const auto lf = leapfrog.run(10'000, options);
    const auto rk = rk4.run(10'000, options);

    const plots::measurements first(lf), second(rk);
    const auto lf_time = first.time(), lf_error = first.energy_error();
    const auto rk_time = second.time(), rk_error = second.energy_error();
    const auto drift = plots::figure::xy()
                           .title("Energy error of the figure eight")
                           .scatter("Leapfrog, dt = 0.01", lf_time.values(), lf_error.values(), {.marker_size = 1.5f})
                           .scatter("RK4, dt = 0.02", rk_time.values(), rk_error.values(), {.marker_size = 1.5f})
                           .xlabel("Time")
                           .ylabel("Relative energy error")
                           .yformat({.format = plots::scientific, .digits = 1});
    plots::plotly::save(drift, {.file = "figure_eight_error.html", .folder = "docs/plots", .window = {.hover = true}});
}
