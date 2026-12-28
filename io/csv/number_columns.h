/** @file
 * Columns of numbers in a CSV file, each with the conversion from its unit to batch units.
 */
#pragma once

#include "columns.h"
#include "core/particle/particle_id.h"
#include "core/range_views.h"
#include "csv_reader.h"
#include "io/namespaces.h"
#include "math/throw_if.h"
#include "math/vector/vec3.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <format>
#include <functional>
#include <span>
#include <string_view>

namespace io::detail
{
/** A column of numbers, and the function that converts one of them to batch units. */
template <math::floating_point R> struct number_column
{
    std::size_t index{};
    std::function<R(R)> to_batch;
};

/** The x, y and z columns of a position or a velocity. */
template <math::floating_point R> using axis_columns = std::array<number_column<R>, 3>;

/** Refuse names that are not in `known`, and names that appear twice. */
inline void check_labels(const csv_reader &file, std::span<const std::string_view> known)
{
    for (const auto &[i, label] : astro::detail::enumerate(file.labels()))
    {
        const auto name = column_name(label);
        if (!std::ranges::contains(known, name))
        {
            file.fail(std::format("Unknown column '{}'", label));
        }
        if (file.find(name) != i)
        {
            file.fail(std::format("Column '{}' appears twice", name));
        }
    }
}

/**
 * Read the unit of a column. Without one, its numbers already use batch units and stay unchanged.
 * `conversion(unit, batch)` is one of the conversions in columns.h.
 */
template <math::floating_point R>
[[nodiscard]] number_column<R> make_column(const csv_reader &file, std::size_t index, const astro::unit_system &batch,
                                           const auto &conversion)
{
    number_column<R> result{index, astro::coordinate_conversion{}};
    file.in_column(index, [&] {
        const auto unit = column_unit(file.labels()[index]);
        if (!unit.empty())
        {
            astro::throw_if(!batch.has_physical_scale(), "A unit needs a batch with physical units");
            result.to_batch = conversion(unit, batch);
        }
    });
    return result;
}

/** Find the three columns of a vector. The file must have all of them. */
template <math::floating_point R>
[[nodiscard]] axis_columns<R> make_axes(const csv_reader &file, const std::array<std::string_view, 3> &names,
                                        const astro::unit_system &batch, const auto &conversion)
{
    const auto axis = [&](std::string_view name) {
        return make_column<R>(file, file.require(name), batch, conversion);
    };
    const auto &[x, y, z] = names;
    return {axis(x), axis(y), axis(z)};
}

/** Read a number in the current line and convert it to batch units. */
template <math::floating_point R> [[nodiscard]] R read_number(const csv_reader &file, const number_column<R> &column)
{
    const auto &[index, to_batch] = column;
    return file.in_column(index, [&] { return to_batch(parse_number<R>(file.text(index))); });
}

template <math::floating_point R>
[[nodiscard]] astro::vec3<R> read_vector(const csv_reader &file, const axis_columns<R> &axes)
{
    const auto &[x, y, z] = axes;
    return {read_number(file, x), read_number(file, y), read_number(file, z)};
}

/** Read a number in the current line that needs no conversion. */
template <math::arithmetic T> [[nodiscard]] T read_plain_number(const csv_reader &file, std::size_t column)
{
    return file.in_column(column, [&] { return parse_number<T>(file.text(column)); });
}

[[nodiscard]] inline particle::particle_id read_id(const csv_reader &file, std::size_t column)
{
    return {read_plain_number<std::size_t>(file, column)};
}
} // namespace io::detail
