/** @file
 * Play a binary or HDF5 recording in synchronized planar and spatial views.
 */
#include "astro.h"
#include "plot/adapters/show.h"
#ifdef ASTRO_VIEWER_HDF5
#include "io/hdf5.h"
#endif

namespace
{
    /// Load one trajectory or simulate the built-in inclined binary when no path is given.
    astro::trajectory recording(int argc, char** argv)
    {
        if (argc == 1)
        {
            auto binary = astro::presets::binary({"A", .5}, {"B", .5},
                {.semi_major_axis=1, .eccentricity=.3, .inclination=.5});
            auto sim = astro::make_simulation<astro::fixed::leapfrog>(std::move(binary), .01);
            return sim.run(20);
        }
#ifdef ASTRO_VIEWER_HDF5
        if (argc == 2) return astro::io::read(argv[1]);
        throw std::invalid_argument("Usage: astro_viewer [trajectory.h5]");
#else
        throw std::invalid_argument("Enable ASTRO_HDF5 to open a trajectory file");
#endif
    }
}

/// Play the same recorded epochs in linked planar and spatial views.
int main(int argc, char** argv)
try
{
    const auto history = recording(argc, argv);
    auto xy = plots::trajectory::xy(history);
    auto xyz = plots::trajectory::xyz(history);
    if (history.frame_count() > 1)
    {
        std::vector<double> times;
        times.reserve(history.frame_count());
        for (std::size_t i = 0; i < history.frame_count(); ++i) times.push_back(history.time(i));
        const plots::series clock("Time", times);
        xy.animate(clock);
        xyz.animate(clock);
    }
    plots::show(plots::matrix({xy, xyz}).legend(), {.interface=true});
}
catch (const std::exception& error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
