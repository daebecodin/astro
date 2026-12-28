#pragma once

#include "core/simulation/trajectory/trajectory.h"
#include "hdf5_diagnostics.h"
#include "math/throw_if.h"

namespace io::detail
{
inline auto read_ids(const File &file)
{
    unsigned version{};
    read_fields{file.getGroup("/")}(schema::version_key, version);
    astro::throw_if(version != schema::version, "Unsupported trajectory schema");
    auto data = file.getDataSet(schema::ids);
    const auto size = vector_length(data);
    astro::throw_if(!size || data.getDataType() != HighFive::AtomicType<std::uint64_t>(),
                    "Expected unsigned 64-bit particle IDs");
    std::vector<id_type> ids;
    ids.reserve(size);
    for (auto id : data.read<std::vector<std::uint64_t>>())
    {
        astro::throw_if<std::overflow_error>(!std::in_range<std::size_t>(id), "Particle ID exceeds platform limits");
        ids.push_back({static_cast<std::size_t>(id)});
    }
    return ids;
}

template <astro::math::floating_point real>
astro::vec3_soa<real> coordinates(const axis_datasets &axes, std::size_t offset, std::size_t rows, std::size_t width,
                           std::size_t slot = 0)
{
    astro::vec3_soa<real> data;
    data.resize(rows * width);
    auto &[x, y, z] = data;
    real *buffers[] = {x.data(), y.data(), z.data()};
    for (std::size_t i = 0; i < axes.size(); ++i)
    {
        axes[i].select({offset, slot}, {rows, width}).read_raw(buffers[i]);
    }
    return data;
}

template <astro::math::floating_point real>
std::optional<astro::nbody::run_metadata<real>> read_metadata(const File &file, std::span<const id_type> ids,
                                                       std::size_t frames, bool velocities,
                                                       astro::nbody::diagnostic_options diagnostics)
{
    if (!file.exist(schema::statistics))
    {
        for (auto key : {schema::solver, schema::recording, schema::gravity, schema::units, "particles/name",
                         "particles/mass", "particles/radius"})
        {
            astro::throw_if(file.exist(key), "Incomplete trajectory metadata");
        }
        return std::nullopt;
    }
    astro::nbody::run_metadata<real> run{};
    auto settings = read_settings<real>(file, ids);
    settings->diagnostics = diagnostics;
    run.settings = std::move(settings);
    statistics(read_fields{file.getGroup(schema::statistics)}, run);
    astro::nbody::detail::check_run(run, frames, velocities);
    return run;
}
} // namespace io::detail
