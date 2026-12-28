/** @file
 * Write a particle batch as lines of a CSV file.
 */
#pragma once

#include "core/particle/particle_batch.h"
#include "core/range_views.h"
#include "csv_writer.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"

#include <ostream>
#include <string>
#include <vector>

namespace io::detail
{
/** Label the columns in the order of write_rows(), with the units of the batch if all have a symbol. */
[[nodiscard]] inline std::vector<std::string> particle_labels(const astro::unit_system &batch)
{
    const auto symbols = symbols_of(batch);
    const auto [length, mass, time, velocity] = symbols.mass.empty() ? unit_symbols{} : symbols;
    std::vector labels{std::string(table_schema::id), std::string(table_schema::name),
                       column_label(table_schema::mass, mass), column_label(table_schema::radius, length)};
    append_axes(labels, table_schema::position, length);
    append_axes(labels, table_schema::velocity, velocity);
    return labels;
}

/** Write the labels and one line per particle. */
template <math::floating_point R> void write_rows(std::ostream &out, const particle::particle_batch<R> &bodies)
{
    auto rows = row_writer(out);
    rows.write_row(particle_labels(bodies.resolved_units()));
    const auto &[positions, velocities] = bodies.initial_state();
    for (const auto &[i, id] : astro::detail::enumerate(bodies.ids()))
    {
        const auto [x, y, z] = positions.at(i);
        const auto [vx, vy, vz] = velocities.at(i);
        rows.write_row(exact_text(id.value), bodies.names()[i], exact_text(bodies.masses()[i]),
                       exact_text(bodies.radii()[i]), exact_text(x), exact_text(y), exact_text(z), exact_text(vx),
                       exact_text(vy), exact_text(vz));
    }
}
} // namespace io::detail
