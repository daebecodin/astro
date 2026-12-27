/** @file
 * Read, write and stream trajectory files with internally managed HDF5 handles.
 */
#pragma once

#include "hdf5/hdf5_reader.h"
#include "hdf5/hdf5_writer.h"
#include "core/simulation/simulation.h"

namespace astro::io
{
    /// Restore an owning trajectory and available metadata from an HDF5 file.
    template<math::floating_point R = double>
    [[nodiscard]] auto read(const std::filesystem::path& path)
    {
        return hdf5_reader<R>(path).read();
    }

    /// Persist a complete trajectory and close the HDF5 file before returning.
    template<math::floating_point R>
    void write(const std::filesystem::path& path, const nbody::trajectory<R>& history,
               hdf5_options options = {})
    {
        hdf5_writer<R> file(path, options);
        file.write(history);
        file.close();
    }

    /// Stream the next simulation interval directly to an HDF5 file.
    template<math::floating_point R, class Solver>
    void record(const std::filesystem::path& path, nbody::simulation<R, Solver>& sim,
                time_input duration, nbody::record_options sampling = {}, hdf5_options options = {})
    {
        const auto span = sim.system().time_value(duration);
        ode::detail::target_time(sim.time(), span);
        nbody::recorder<R> capture(std::move(sampling));
        hdf5_writer<R> file(path, options);
        sim.record(span, capture, file);
        file.close();
    }
}
