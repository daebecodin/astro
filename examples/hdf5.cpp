/** @file
 * Compare a saved Leapfrog trajectory with DOPRI54 from the same initial state.
 */
#include "astro.h"
#include "io.h"
#include "plot.h"

#include <filesystem>

/// Create the reference recording once and reuse its initial conditions.
int main()
{
    using namespace astro;
    const std::filesystem::path file = "binary.h5";
    if (!std::filesystem::exists(file))
    {
        auto leapfrog = make_sim(presets::binary(), fixed::leapfrog(.01));
        io::write(file, leapfrog.run(20));
    }

    io::initial(file);
    const auto reference = io::read(file);
    const initial_conditions start = io::load(file);
    auto dopri = make_sim(start, adaptive::dopri54(.01, {.rtol = 1e-10, .atol = 1e-12}));
    const auto history = dopri.run(20, {.save_interval = .01});

    const plots::comparison compare(reference, history);
    plots::matrix({compare.xy(), compare.energy_error()}).interface().show();
}
