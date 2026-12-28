/** @file
 * Read a CSV file line by line, and name the line and the column of every problem.
 */
#pragma once

#include "columns.h"
#include "files.h"
#include "math/concepts.h"
#include "math/numeric/numerical.h"

#include <algorithm>
#include <charconv>
#include <cstddef>
#include <csv.hpp>
#include <filesystem>
#include <format>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace io::detail
{
/**
 * Convert a whole field to a number.
 *
 * std::from_chars returns the number closest to the text. The conversion in csv-parser changes the
 * last digits of many numbers and refuses some valid ones.
 */
template <astro::math::arithmetic T> [[nodiscard]] T parse_number(std::string_view text)
{
    /* Some programs write +1.5, which from_chars does not accept. */
    const bool plus = text.starts_with('+') && !text.starts_with("+-");
    const char *const begin = text.data() + (plus ? 1 : 0);
    const char *const end = text.data() + text.size();
    T value{};
    const auto [last, error] = std::from_chars(begin, end, value);
    if (error == std::errc::result_out_of_range)
    {
        throw std::invalid_argument(std::format("'{}' is outside the range of the number type", text));
    }
    if (error != std::errc{} || last != end || !astro::numeric::finite(value))
    {
        constexpr auto expected = std::integral<T> ? "a whole number from 0" : "a finite number";
        throw std::invalid_argument(std::format("'{}' is not {}", text, expected));
    }
    return value;
}

/**
 * One open CSV file. The first line labels the columns, and next() moves from line to line.
 *
 * Spaces around a field are ignored, and lines without any text are skipped.
 */
class csv_reader
{
    std::filesystem::path path_;
    ::csv::CSVReader rows_;
    ::csv::CSVRow row_;
    std::size_t line_ = 1;
    std::size_t next_line_ = 2;

    /** Fix the format, because csv-parser would otherwise guess it from the contents. */
    static ::csv::CSVFormat file_format()
    {
        ::csv::CSVFormat result;
        result.delimiter(',').header_row(0).trim({' ', '\t'});
        /* The default drops a line with a missing or an extra field without a word. */
        result.variable_columns(::csv::VariableColumnPolicy::KEEP);
        /* All I/O of this library runs on the thread that calls it. */
        result.threading(false);
        return result;
    }

    /** Lines that the current row takes in the file. A quoted name can contain line breaks. */
    [[nodiscard]] std::size_t row_lines() const
    {
        std::size_t lines = 1;
        for (const std::string_view field : row_.to_sv_range())
        {
            lines += static_cast<std::size_t>(std::ranges::count(field, '\n'));
        }
        return lines;
    }

    [[nodiscard]] bool is_blank() const
    {
        return std::ranges::all_of(row_.to_sv_range(), [](std::string_view field) { return field.empty(); });
    }

  public:
    explicit csv_reader(const std::filesystem::path &path) : path_(path), rows_(open_file(path), file_format())
    {
    }

    /** The column labels as written, with their units. */
    [[nodiscard]] const std::vector<std::string> &labels() const
    {
        return rows_.get_col_names();
    }

    /** The position of a column, given its name without the unit. */
    [[nodiscard]] std::optional<std::size_t> find(std::string_view name) const
    {
        const auto match = std::ranges::find(labels(), name, column_name);
        if (match == labels().end())
        {
            return std::nullopt;
        }
        return static_cast<std::size_t>(match - labels().begin());
    }

    /** The position of a column that the file must have. */
    [[nodiscard]] std::size_t require(std::string_view name) const
    {
        const auto index = find(name);
        if (!index)
        {
            fail(std::format("Missing column '{}'", name));
        }
        return *index;
    }

    /** The number of the current line, counted from one like in a text editor. */
    [[nodiscard]] std::size_t line() const
    {
        return line_;
    }

    /** Move to the next line that contains text. Return false at the end of the file. */
    bool next()
    {
        while (rows_.read_row(row_))
        {
            line_ = next_line_;
            next_line_ += row_lines();
            if (is_blank())
            {
                continue;
            }
            if (row_.size() != labels().size())
            {
                fail(std::format("Found {} fields for {} columns", row_.size(), labels().size()));
            }
            return true;
        }
        return false;
    }

    /** The text of one field in the current line. It stays valid until the next call of next(). */
    [[nodiscard]] std::string_view text(std::size_t column) const
    {
        return row_[column].get_sv();
    }

    /** The current place for a message, such as "bodies.csv, line 3". */
    [[nodiscard]] std::string place() const
    {
        return std::format("{}, line {}", path_.string(), line_);
    }

    /** Report a problem with the current line. */
    [[noreturn]] void fail(std::string_view problem) const
    {
        throw std::invalid_argument(std::format("{}: {}", place(), problem));
    }

    /** Return the result of `action`. If it throws, the new message also names the line and the column. */
    template <class Action> auto in_column(std::size_t column, Action &&action) const
    {
        try
        {
            return action();
        }
        catch (const std::exception &error)
        {
            throw std::invalid_argument(std::format("{}, column '{}': {}", place(), labels()[column], error.what()));
        }
    }
};
} // namespace io::detail
