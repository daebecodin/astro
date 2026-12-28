/** @file
 * Write a trajectory as lines of a CSV file.
 */
#pragma once

#include "core/simulation/recording/metadata.h"
#include "csv_writer.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"

#include <array>
#include <cstddef>
#include <optional>
#include <ostream>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace io::detail
{
/** What the columns of a trajectory need to know before its first frame. */
template <math::floating_point R> struct trajectory_layout
{
    std::span<const particle::particle_id> ids;
    bool velocities;
    const std::vector<nbody::recorded_particle<R>> *particles; /**< Null without run settings. */
    std::optional<nbody::physical_scales> scales;
};

/** The units in the labels. A file with masses needs a symbol for their unit too, or it names none. */
template <math::floating_point R> [[nodiscard]] unit_symbols trajectory_symbols(const trajectory_layout<R> &layout)
{
    const auto symbols = layout.scales ? symbols_of(layout.scales->system()) : unit_symbols{};
    return layout.particles && symbols.mass.empty() ? unit_symbols{} : symbols;
}

/** Writes the labels and then one line per particle for each frame. */
template <math::floating_point R> class trajectory_rows
{
    decltype(row_writer(std::declval<std::ostream &>())) rows_;
    std::vector<std::vector<std::string>> properties_; /**< The fields of each particle that never change. */
    std::vector<std::string> fields_;

    void write_labels(const trajectory_layout<R> &layout)
    {
        const auto [length, mass, time, velocity] = trajectory_symbols(layout);
        std::vector labels{column_label(table_schema::time, time), std::string(table_schema::id)};
        if (layout.particles)
        {
            labels.append_range(std::array{std::string(table_schema::name), column_label(table_schema::mass, mass),
                                           column_label(table_schema::radius, length)});
        }
        append_axes(labels, table_schema::position, length);
        if (layout.velocities)
        {
            append_axes(labels, table_schema::velocity, velocity);
        }
        rows_.write_row(labels);
    }

    void add(const astro::vec3<R> &vector)
    {
        const auto &[x, y, z] = vector;
        fields_.append_range(std::array{exact_text(x), exact_text(y), exact_text(z)});
    }

  public:
    trajectory_rows(std::ostream &out, const trajectory_layout<R> &layout) : rows_(row_writer(out))
    {
        write_labels(layout);
        for (std::size_t i = 0; i < layout.ids.size(); ++i)
        {
            auto &fields = properties_.emplace_back(std::vector{exact_text(layout.ids[i].value)});
            if (layout.particles)
            {
                const auto &[id, name, mass, radius] = layout.particles->at(i);
                fields.append_range(std::array{name, exact_text(mass), exact_text(radius)});
            }
        }
    }

    /** Write one frame. `velocities` is null if the layout has none. */
    void write(R time, const auto &positions, const auto *velocities)
    {
        const auto time_text = exact_text(time);
        for (std::size_t i = 0; i < properties_.size(); ++i)
        {
            fields_.assign({time_text});
            fields_.append_range(properties_[i]);
            add(positions.at(i));
            if (velocities)
            {
                add(velocities->at(i));
            }
            rows_.write_row(fields_);
        }
    }
};
} // namespace io::detail
