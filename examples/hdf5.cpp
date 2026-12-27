/** @file
 * Replay a saved trajectory without constructing a solver.
 */
#include "astro.h"
#include "plot.h"
#include "io/hdf5.h"

/// Load the supplied HDF5 file once and share its clock across projections.
int main(int argc, char** argv)
try
{
    if (argc != 2) throw std::invalid_argument("Usage: astro_hdf5_viewer trajectory.h5");
    const auto history = astro::io::read(argv[1]);
    auto xy = plots::trajectory::xy(history);
    auto xyz = plots::trajectory::xyz(history);
    plots::show(plots::matrix({xy, xyz}).animate().legend(), {.interface=true});
}
catch (const std::exception& error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
