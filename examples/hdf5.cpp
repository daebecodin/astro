/** @file
 * Save a binary trajectory and replay the recording from HDF5.
 */
#include "io/hdf5.h"
#include "astro.h"
#include "plot.h"

#include <filesystem>

/// Create the recording once and replay it on subsequent runs.
int main()
{
    const std::filesystem::path file = "binary.h5";
    if (!std::filesystem::exists(file))
    {
        auto sim = astro::make_simulation<astro::fixed::leapfrog>(astro::presets::binary(), .01);
        astro::io::write(file, sim.run(20));
    }

    const auto history = astro::io::read(file);
    auto xy = plots::trajectory::xy(history);
    auto xyz = plots::trajectory::xyz(history);
    plots::show(plots::matrix({xy, xyz}).animate().legend(), {.interface = true});
}
