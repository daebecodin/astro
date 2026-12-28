#pragma once

#include "core/simulation/trajectory/trajectory.h"
#include "hdf5_diagnostics.h"
#include "io/namespaces.h"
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

template <math::floating_point real>
astro::vec3_soa<real> coordinates(const axis_datasets &axes, std::size_t offset, std::size_t rows, std::size_t width,
                           std::size_t slot = 0)
{
    astro::vec3_soa<real> data;
    data.resize(rows * width);
    for_each_axis(axes, data, [&](const DataSet &axis, auto &component) {
        axis.select({offset, slot}, {rows, width}).read_raw(component.data());
    });
    return data;
}

/** Without a run summary, a file must not contain any of the settings that belong to one. */
inline void check_no_settings(const File &file)
{
    const auto particles = file.getGroup(schema::particles);
    const bool groups = file.exist(schema::solver) || file.exist(schema::recording) || file.exist(schema::gravity) ||
                        file.exist(schema::units);
    const bool columns = particles.exist(field::name) || particles.exist(field::mass) || particles.exist(field::radius);
    astro::throw_if(groups || columns, "Incomplete trajectory metadata");
}

/** Read the run summary and settings. Trajectories saved without a run have neither. */
template <math::floating_point real>
std::optional<nbody::run_metadata<real>> read_metadata(const File &file, std::span<const id_type> ids,
                                                       nbody::diagnostic_options diagnostics)
{
    if (!file.exist(schema::statistics))
    {
        check_no_settings(file);
        return std::nullopt;
    }
    nbody::run_metadata<real> run{};
    auto settings = read_settings<real>(file, ids);
    settings->diagnostics = diagnostics;
    run.settings = std::move(settings);
    statistics(read_fields{file.getGroup(schema::statistics)}, run);
    return run;
}
} // namespace io::detail
