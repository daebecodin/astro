#pragma once

#include "core/settings.h"
#include "core/simulation/recording/diagnostics.h"
#include "hdf5_metadata.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include <algorithm>
#include <concepts>
#include <optional>
#include <vector>

namespace io::detail
{
template <typename T> DataSet create_column(Group &group, const char *name, unsigned compression)
{
    return create_series<T>(group, name, {astro::settings::max_batch_rows}, compression);
}

/** Create a column only if it was selected. */
template <typename T>
std::optional<DataSet> create_optional_column(bool selected, Group &group, const char *name, unsigned compression)
{
    return selected ? std::optional{create_column<T>(group, name, compression)} : std::nullopt;
}

template <math::floating_point real>
diagnostic_datasets create_diagnostics(File &file, const nbody::diagnostic_options &options, unsigned compression)
{
    namespace key = schema::diagnostic;
    const auto &[every, timesteps, evaluations, rejections] = options;
    auto group = file.createGroup(schema::diagnostics);
    write_fields{group}(key::save_every, every);
    return {
        .save_every = every,
        .times = create_column<real>(group, key::time, compression),
        .timesteps = create_optional_column<real>(timesteps, group, key::timestep, compression),
        .evaluations = create_optional_column<std::uint64_t>(evaluations, group, key::evaluations, compression),
        .rejections = create_optional_column<std::uint64_t>(rejections, group, key::rejections, compression),
    };
}

inline nbody::diagnostic_options diagnostic_settings(const diagnostic_datasets &data)
{
    auto &[cadence, time_column, step_column, evaluation_column, rejection_column] = data;
    return {cadence, step_column.has_value(), evaluation_column.has_value(), rejection_column.has_value()};
}

/**
 * Call visit(dataset, values) for each optional column that the file contains.
 *
 * Times are not visited. Every file has them, and they are written last but read first.
 */
void visit_recorded_columns(auto &data, auto &samples, auto &&visit)
{
    auto &[cadence, time_column, step_column, evaluation_column, rejection_column] = data;
    auto &[times, timesteps, evaluations, rejections] = samples;
    const auto visit_recorded = [&visit](auto &column, auto &values) {
        if (column)
        {
            visit(*column, values);
        }
    };
    visit_recorded(step_column, timesteps);
    visit_recorded(evaluation_column, evaluations);
    visit_recorded(rejection_column, rejections);
}

template <typename T> void write_column(DataSet &column, std::size_t offset, const std::vector<T> &values)
{
    column.resize({offset + values.size()});
    column.select({offset}, {values.size()}).write_raw(values.data());
}

/* Publish timestamps after all selected values for this batch. */
template <math::floating_point real>
void write_diagnostics(diagnostic_datasets &data, std::size_t offset, const nbody::diagnostic_history<real> &samples)
{
    visit_recorded_columns(data, samples,
                           [offset](auto &column, const auto &values) { write_column(column, offset, values); });
    write_column(data.times, offset, samples.times);
}

inline std::size_t diagnostic_interval(const Group &group)
{
    constexpr auto key = schema::diagnostic::save_every;
    astro::throw_if(!group.hasAttribute(key), "Missing diagnostic interval");
    std::size_t every{};
    read_fields{group}(key, every);
    return every;
}

inline DataSet open_diagnostic_times(const Group &group, const HighFive::DataType &type)
{
    constexpr auto key = schema::diagnostic::time;
    astro::throw_if(!group.exist(key), "Missing diagnostic times");
    auto times = group.getDataSet(key);
    astro::throw_if(times.getDataType() != type, "Invalid diagnostic time type");
    return times;
}

inline std::optional<DataSet> open_column(const Group &group, const char *name, const HighFive::DataType &type,
                                          std::size_t size)
{
    if (!group.exist(name))
    {
        return std::nullopt;
    }
    auto column = group.getDataSet(name);
    astro::throw_if(vector_length(column) != size || column.getDataType() != type,
                    "Inconsistent diagnostic dimensions or type");
    return column;
}

inline std::optional<diagnostic_datasets> open_diagnostics(const File &file, const HighFive::DataType &type)
{
    if (!file.exist(schema::diagnostics))
    {
        return std::nullopt;
    }

    namespace key = schema::diagnostic;
    const auto group = file.getGroup(schema::diagnostics);
    const HighFive::AtomicType<std::uint64_t> counter;
    diagnostic_datasets data{diagnostic_interval(group), open_diagnostic_times(group, type)};
    auto &[cadence, time_column, step_column, evaluation_column, rejection_column] = data;
    const auto size = vector_length(time_column);
    step_column = open_column(group, key::timestep, type, size);
    evaluation_column = open_column(group, key::evaluations, counter, size);
    rejection_column = open_column(group, key::rejections, counter, size);
    nbody::detail::check_diagnostic_options(diagnostic_settings(data));
    return data;
}

inline std::vector<std::size_t> read_counts(const DataSet &column, std::size_t offset, std::size_t count)
{
    const auto selection = column.select({offset}, {count});
    if constexpr (sizeof(std::size_t) < sizeof(std::uint64_t))
    {
        auto values = selection.read<std::vector<std::uint64_t>>();
        astro::throw_if(!std::ranges::all_of(values, [](auto n) { return std::in_range<std::size_t>(n); }),
                        "Invalid diagnostic counters");
        return {values.begin(), values.end()};
    }
    return selection.read<std::vector<std::size_t>>();
}

/** Read one range of values. Counters are checked because the file always stores 64 bits. */
template <typename T> std::vector<T> read_column(const DataSet &column, std::size_t offset, std::size_t count)
{
    if constexpr (std::same_as<T, std::size_t>)
    {
        return read_counts(column, offset, count);
    }
    else
    {
        return column.select({offset}, {count}).read<std::vector<T>>();
    }
}

template <math::floating_point real>
nbody::diagnostic_history<real> read_diagnostics(const diagnostic_datasets &data, std::size_t offset, std::size_t count)
{
    nbody::diagnostic_history<real> samples;
    samples.times = read_column<real>(data.times, offset, count);
    visit_recorded_columns(data, samples, [&]<typename T>(const DataSet &column, std::vector<T> &values) {
        values = read_column<T>(column, offset, count);
    });
    nbody::detail::check_diagnostic_history<real>(samples);
    return samples;
}
} // namespace io::detail
