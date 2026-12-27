/** @file
 * Compare two million years of the equal-mass figure-eight orbit.
 * Initial conditions from Chenciner and Montgomery, Figure 1.
 */
#include "astro.h"
#include "io.h"
#include "plot.h"

/// Use the same normalized physical system for a fixed and an adaptive integrator.
int main()
{
    using namespace astro;

    particle_batch bodies(units::normalized(solar_masses(1), years(100'000)));
    bodies.add({"A", 1, 0, {.97000436, -.24308753, 0}, {.466203685, .43236573, 0}});
    bodies.add({"B", 1, 0, {-.97000436, .24308753, 0}, {.466203685, .43236573, 0}});
    bodies.add({"C", 1, 0, {0, 0, 0}, {-.93240737, -.86473146, 0}});

    const auto system = make_system(bodies);
    auto leapfrog = make_sim(system, fixed::leapfrog(years(100)));
    auto dopri = make_sim(system, adaptive::dopri54(years(100), {.rtol = 1e-10, .atol = 1e-12}));

    const run_options options{.save_interval = years(1'000), .endpoint = ode::endpoint_policy::exact};
    const io::console report{.time = units::year};
    const auto lf = leapfrog.report(report).run(megayears(2), options);
    const auto dp = dopri.report(report).run(megayears(2), options);

    const plots::comparison compare(lf, dp);
    plots::matrix({{plots::trajectory::xy(lf).title("Leapfrog"), plots::trajectory::xy(dp).title("DOPRI54")},
                   {compare.energy_error(), compare.angular_momentum_error()}})
        .interface()
        .show();
}
