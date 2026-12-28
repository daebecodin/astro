/** @file
 * Write a particle batch to a CSV file.
 */
#pragma once

#include "columns.h"
#include "core/cleanup.h"
#include "core/particle/particle_batch.h"
#include "core/range_views.h"
#include "files.h"
#include "io/namespaces.h"

#include <csv.hpp>
#include <filesystem>
#include <format>
#include <ostream>
#include <string>
#include <string_view>
#include <vector>

namespace io
{
struct csv_options
{
    bool overwrite = false;
};

namespace detail
{
/** Label the columns in the order of write_rows(), with the units of the batch. */
[[nodiscard]] inline std::vector<std::string> particle_labels(const astro::unit_system &batch)
{
    const auto length = symbol_of(batch.length, length_units);
    const auto mass = symbol_of(batch.mass, mass_units);
    const auto time = symbol_of(batch.time, time_units);
    const auto velocity = length.empty() || time.empty() ? "" : std::format("{}/{}", length, time);

    std::vector labels{std::string(csv_schema::id), std::string(csv_schema::name), column_label(csv_schema::mass, mass),
                       column_label(csv_schema::radius, length)};
    for (const auto axis : csv_schema::position)
    {
        labels.push_back(column_label(axis, length));
    }
    for (const auto axis : csv_schema::velocity)
    {
        labels.push_back(column_label(axis, velocity));
    }
    return labels;
}

/** Write the labels and one line per particle. */
template <math::floating_point R> void write_rows(std::ostream &out, const particle::particle_batch<R> &bodies)
{
    /*
     * std::format writes the shortest text that gives the same number again. csv-parser would keep only
     * five decimals and turn 1e-10 into 0, so it receives finished text and only adds the quotes.
     */
    const auto text = [](auto value) { return std::format("{}", value); };

    auto rows = ::csv::make_csv_writer(out).set_auto_flush(false);
    rows.write_row(particle_labels(bodies.resolved_units()));
    const auto &[positions, velocities] = bodies.initial_state();
    for (const auto &[i, id] : astro::detail::enumerate(bodies.ids()))
    {
        const auto [x, y, z] = positions.at(i);
        const auto [vx, vy, vz] = velocities.at(i);
        rows.write_row(text(id.value), bodies.names()[i], text(bodies.masses()[i]), text(bodies.radii()[i]), text(x),
                       text(y), text(z), text(vx), text(vy), text(vz));
    }
}

/** Write a complete file, or leave none behind. */
template <math::floating_point R>
void write_particles(const std::filesystem::path &path, const particle::particle_batch<R> &bodies, csv_options options)
{
    auto file = create_file(path, options.overwrite);
    const auto save = [&] {
        write_rows(file, bodies);
        /* A full disk may show up only here, when the last buffered lines are written. */
        file.close();
        if (!file)
        {
            throw_file_error("Cannot write the file", path);
        }
    };
    const auto remove_partial_file = [&] {
        file.close();
        std::filesystem::remove(path);
    };
    astro::detail::cleanup_on_failure(save, remove_partial_file);
}
} // namespace detail
} // namespace io
