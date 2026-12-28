/** @file
 * Write a trajectory as lines of a CSV file.
 */
#pragma once

#include "columns.h"
#include "core/range_views.h"
#include "core/simulation/trajectory/trajectory.h"
#include "csv_writer.h"
#include "io/namespaces.h"

#include <array>
#include <cstddef>
#include <ostream>
#include <string>
#include <vector>

namespace io::detail
{
/** The recorded particles with their names. A trajectory without run settings does not have them. */
template <math::floating_point R>
[[nodiscard]] const std::vector<nbody::recorded_particle<R>> *named_particles(const nbody::trajectory<R> &history)
{
    const auto &metadata = history.metadata();
    return metadata && metadata->settings ? &metadata->settings->particles : nullptr;
}

/** Label the columns in the order of write_rows(), with the units of the recording. */
template <math::floating_point R>
[[nodiscard]] std::vector<std::string> trajectory_labels(const nbody::trajectory<R> &history)
{
    const auto units = history.has_physical_units() ? symbols_of(history.units()) : unit_symbols{};
    std::vector labels{column_label(csv_schema::time, units.time), std::string(csv_schema::id)};
    if (named_particles(history))
    {
        labels.emplace_back(csv_schema::name);
    }
    append_axes(labels, csv_schema::position, units.length);
    if (history.has_velocities())
    {
        append_axes(labels, csv_schema::velocity, units.velocity);
    }
    return labels;
}

/** Write the labels and one line per particle and time. */
template <math::floating_point R> void write_rows(std::ostream &out, const nbody::trajectory<R> &history)
{
    auto rows = row_writer(out);
    rows.write_row(trajectory_labels(history));
    const auto *particles = named_particles(history);
    std::vector<std::string> fields;
    const auto add = [&](const astro::vec3<R> &vector) {
        const auto &[x, y, z] = vector;
        fields.append_range(std::array{exact_text(x), exact_text(y), exact_text(z)});
    };
    for (std::size_t frame = 0; frame < history.frame_count(); ++frame)
    {
        const auto &[time, positions, velocities] = history.frame(frame);
        for (const auto &[i, id] : astro::detail::enumerate(history.ids()))
        {
            fields.assign({exact_text(time), exact_text(id.value)});
            if (particles)
            {
                fields.push_back(particles->at(i).name);
            }
            add(positions.at(i));
            if (velocities)
            {
                add(velocities->at(i));
            }
            rows.write_row(fields);
        }
    }
}
} // namespace io::detail
