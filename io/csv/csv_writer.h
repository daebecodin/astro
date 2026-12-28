/** @file
 * Write complete CSV files, with numbers that keep every digit.
 */
#pragma once

#include "columns.h"
#include "core/cleanup.h"
#include "io/files.h"

#include <array>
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
/**
 * Write the shortest text that gives the same number again.
 *
 * csv-parser would keep only five decimals and turn 1e-10 into 0, so it receives finished text and
 * only adds the commas and quotes.
 */
[[nodiscard]] std::string exact_text(auto number)
{
    return std::format("{}", number);
}

/** Label the three columns of a vector. */
inline void append_axes(std::vector<std::string> &labels, const std::array<std::string_view, 3> &names,
                        std::string_view unit)
{
    for (const auto name : names)
    {
        labels.push_back(column_label(name, unit));
    }
}

/** Collect the lines in memory first. They go to the disk in larger blocks. */
[[nodiscard]] inline auto row_writer(std::ostream &out)
{
    return ::csv::make_csv_writer(out).set_auto_flush(false);
}

/** Create a file and let `write(stream)` fill it. A failure leaves no partial file behind. */
void save_csv(const std::filesystem::path &path, csv_options options, const auto &write)
{
    auto file = create_file(path, options.overwrite);
    const auto save = [&] {
        write(file);
        /* A full disk may show up only here, when the last lines are written. */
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
