/** @file
 * What all tables with labelled columns have in common, whether their rows are text or numbers.
 */
#pragma once

#include "columns.h"
#include "io/namespaces.h"

#include <algorithm>
#include <cstddef>
#include <exception>
#include <format>
#include <optional>
#include <string_view>

namespace io::detail
{
/**
 * Find columns by their names.
 *
 * A file format inherits these functions and supplies the rest:
 *
 *     labels()                the names with their units, such as "x [AU]"
 *     fail(problem, column)   throw, and say where in the file the problem is
 *     next(), line()          move from row to row, and count them
 *     number<T>(column)       a number in the current row
 *     text(column)            a text in the current row
 */
struct table
{
    /** The position of a column, given its name without the unit. */
    [[nodiscard]] std::optional<std::size_t> find(this const auto &self, std::string_view name)
    {
        const auto &labels = self.labels();
        const auto match = std::ranges::find(labels, name, column_name);
        if (match == labels.end())
        {
            return std::nullopt;
        }
        return static_cast<std::size_t>(match - labels.begin());
    }

    /** The position of a column that the file must have. */
    [[nodiscard]] std::size_t require(this const auto &self, std::string_view name)
    {
        const auto index = self.find(name);
        if (!index)
        {
            self.fail(std::format("Missing column '{}'", name));
        }
        return *index;
    }

    /** Return the result of `action`. If it throws, the new message also names the row and the column. */
    template <class Action> auto in_column(this const auto &self, std::size_t column, Action &&action)
    {
        try
        {
            return action();
        }
        catch (const std::exception &error)
        {
            self.fail(error.what(), column);
        }
    }
};
} // namespace io::detail
