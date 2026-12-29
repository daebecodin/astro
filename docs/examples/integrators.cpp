/** @file
 * How much accuracy does each integrator give for its work? An eccentric binary for 100 periods.
 */
#include "astro.h"
#include "plot.h"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <print>
#include <ranges>
#include <string>
#include <vector>

using namespace astro;

constexpr double period = 2 * std::numbers::pi; // with G M = 1 and a = 1
constexpr double run_time = 100 * period;

struct cost_curve
{
    std::string name;
    std::vector<double> evaluations, error;

    /// Run one setting. Keep the force evaluations and the largest relative energy error of all steps.
    void measure(auto method)
    {
        const auto stars = presets::binary({"A", .5}, {"B", .5}, {.semi_major_axis = 1, .eccentricity = .5});
        auto sim = make_sim(stars, method);
        const auto history = sim.run(run_time);
        const auto change = plots::measurements(history).energy_error();
        const auto size = [](double value) { return std::abs(value); };
        evaluations.push_back(static_cast<double>(sim.solver().get_neval()));
        error.push_back(std::ranges::max(change.values() | std::views::transform(size)));
        std::println("{:10} {:>9.0f} evaluations   error {:.1e}", name, evaluations.back(), error.back());
    }
};

int main()
{
    cost_curve leapfrog{"Leapfrog"}, rk4{"RK4"}, dopri54{"DOPRI54"}, vern98{"Vern98"}, gr15{"GR15"};
    for (int steps = 50; steps <= 3200; steps *= 2) // per period
    {
        leapfrog.measure(fixed::leapfrog(period / steps));
        rk4.measure(fixed::rk4(period / steps));
    }
    for (const double rtol : {1e-4, 1e-6, 1e-8, 1e-10, 1e-12})
    {
        dopri54.measure(adaptive::dopri54({.dt = .01, .rtol = rtol, .atol = rtol}));
        vern98.measure(adaptive::vern98({.dt = .01, .rtol = rtol, .atol = rtol}));
    }
    for (const double rtol : {1e-3, 1e-5, 1e-7, 1e-9})
    {
        gr15.measure(adaptive::gr15({.dt = .01, .rtol = rtol}));
    }

    auto fig = plots::figure::xy()
                   .title("Eccentric binary (e = 0.5) after 100 periods")
                   .loglog()
                   .xlabel("Force evaluations")
                   .ylabel("Largest relative energy error")
                   .yformat({.format = plots::scientific, .digits = 0});
    for (const auto &[name, evaluations, error] : {leapfrog, rk4, dopri54, vern98, gr15})
    {
        fig = std::move(fig).line(name, evaluations, error,
                                  {.width = 2, .marker = plots::marker::circle, .marker_size = 4});
    }
    plots::plotly::save(fig, {.file = "integrators.html", .folder = "docs/plots", .window = {.hover = true}});
}
