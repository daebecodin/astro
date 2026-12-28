#pragma once

#include <array>
#include <highfive/highfive.hpp>
#include <optional>
#include <string>
#include <vector>

namespace io::schema
{
inline constexpr unsigned version = 1;
inline constexpr auto version_key = "schema_version";
inline constexpr auto particles = "particles";
inline constexpr auto ids = "particles/id";
inline constexpr auto time = "trajectory/time";
inline constexpr auto velocity = "trajectory/velocity";
inline constexpr std::array positions{"trajectory/position/x", "trajectory/position/y", "trajectory/position/z"};
inline constexpr std::array velocities{"trajectory/velocity/x", "trajectory/velocity/y", "trajectory/velocity/z"};

inline constexpr auto diagnostics = "diagnostics";
namespace diagnostic
{
inline constexpr auto save_every = "save_every";
inline constexpr auto time = "time";
inline constexpr auto timestep = "timestep";
inline constexpr auto evaluations = "evaluations";
inline constexpr auto rejections = "rejections";
} // namespace diagnostic

inline constexpr auto solver = "solver";
inline constexpr auto gravity = "gravity";
inline constexpr auto units = "units";
inline constexpr auto recording = "recording";
inline constexpr auto save_times = "save_times";
inline constexpr auto statistics = "statistics";

/**
 * Attribute and column names used in more than one place. Changing one makes older files
 * unreadable. Names used once are written directly in the *_fields functions, which serve
 * the reader and the writer alike.
 */
namespace field
{
inline constexpr auto name = "name";
inline constexpr auto mass = "mass";
inline constexpr auto radius = "radius";
inline constexpr auto absolute_tolerance = "atol"; /**< Marks an adaptive solver. */
inline constexpr auto save_interval = "save_interval";
inline constexpr auto interrupted = "interrupted";
inline constexpr auto gravity_solver = "solver";
inline constexpr auto opening_angle = "opening_angle";

/** Values of the gravity_solver attribute. */
inline constexpr auto direct = "Direct";
inline constexpr auto barnes_hut = "BarnesHut";

/** Physical references. A file stores either all four or none. */
inline constexpr auto meters = "meters";
inline constexpr auto gm = "gm";
inline constexpr auto seconds = "seconds";
inline constexpr auto mode = "mode";
inline constexpr std::array references{meters, gm, seconds, mode};
} // namespace field
} // namespace io::schema

namespace io::detail
{
using axis_datasets = std::array<HighFive::DataSet, 3>;

/** Reader and writer keep handles in the same component order. */
struct datasets_type
{
    HighFive::DataSet times;
    axis_datasets positions;
    std::optional<axis_datasets> velocities;
};

struct diagnostic_datasets
{
    std::size_t save_every;
    HighFive::DataSet times;
    std::optional<HighFive::DataSet> timesteps{}, evaluations{}, rejections{};
};

/* Only the leading dimension grows as samples arrive. */
template <typename T>
HighFive::DataSet create_series(auto &parent, const std::string &name, std::vector<std::size_t> shape,
                                unsigned compression)
{
    HighFive::DataSetCreateProps props;
    props.add(HighFive::Chunking(std::vector<hsize_t>(shape.begin(), shape.end())));
    if (compression)
    {
        props.add(HighFive::Deflate(compression));
    }
    auto maximum = shape;
    maximum.front() = HighFive::DataSpace::UNLIMITED;
    shape.front() = 0;
    return parent.template createDataSet<T>(name, HighFive::DataSpace(shape, maximum), props);
}

inline axis_datasets axes(const std::array<const char *, 3> &paths, auto &&dataset)
{
    return {dataset(paths[0]), dataset(paths[1]), dataset(paths[2])};
}

/** Call visit(dataset, component) for x, y and z, in that order. */
void for_each_axis(auto &axes, auto &components, auto &&visit)
{
    auto &[x_axis, y_axis, z_axis] = axes;
    auto &[x, y, z] = components;
    visit(x_axis, x);
    visit(y_axis, y);
    visit(z_axis, z);
}
} // namespace io::detail
