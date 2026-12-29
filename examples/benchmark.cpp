/** @file
 * Compare accuracy and runtime for a normalized circular binary.
 */
#include "astro.h"
#include "io.h"
#include "plot.h"

/// Display all four benchmark figures in one page.
int main()
{
    using namespace astro;
    using enum astro::integrator;

    const auto binary = presets::binary();

    constexpr astro::methods methods{integrators{leapfrog, rk4, dopri54}, steps{.125, .0625},
                                     tolerances{tolerance{1e-8, 1e-11}}};

    astro::bench benchmark(binary, methods);
    const auto results = benchmark.run(20);
    io::print(results);
    const plots::comparison compare(results);

    const auto dashboard = plots::matrix({{compare.energy_vs_runtime(), compare.error_vs_runtime()},
                                          {compare.error_vs_time(), compare.cost_vs_error()}});

    dashboard.show({.toolbar = true, .hover = true});
}
