/** @file
 * Compare accuracy and runtime for a normalized circular binary.
 */
#include "astro.h"
#include "plot.h"

/// Display the four benchmark figures or export them to the supplied directory.
int main(int argc, char** argv)
try
{
    using namespace astro;
    using enum astro::integrator;
    if (argc > 2) throw std::invalid_argument("Usage: astro_bench [output-directory]");

    const auto binary = presets::binary();
    constexpr astro::methods methods{
        integrators{leapfrog, rk4, dopri54},
        steps{.125, .0625},
        tolerances{tolerance{1e-8, 1e-11}}
    };

    astro::bench benchmark(binary, methods);
    const auto results = benchmark.run(20);
    const plots::comparison compare(results);

    auto dashboard = plots::matrix({
        {compare.energy_vs_runtime(), compare.error_vs_runtime()},
        {compare.error_vs_time(), compare.cost_vs_error()}
    });

    if (argc == 2) plots::save(std::move(dashboard), "benchmark.png", argv[1]);
    else plots::show(std::move(dashboard), {.overlay=true});
}
catch (const std::exception& error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
