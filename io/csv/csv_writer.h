/** @file
 * Write complete CSV files, with numbers that keep every digit.
 */
#pragma once

#include "core/cleanup.h"
#include "io/files.h"
#include "io/tables/columns.h"

#include <array>
#include <csv.hpp>
#include <filesystem>
#include <format>
#include <fstream>
#include <ostream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

/** The files that can belong to a trajectory: `orbit.run.csv` and `orbit.diagnostics.csv`. */
namespace io::csv_schema
{
inline constexpr std::string_view run_file = "run";
inline constexpr std::string_view diagnostics_file = "diagnostics";
} // namespace io::csv_schema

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

/** A new text file that reports a failed write with its path and its reason. */
struct text_file
{
    std::filesystem::path path;
    std::ofstream stream;

    explicit text_file(std::filesystem::path file) : path(std::move(file)), stream(create_file(path, false))
    {
    }

    /** Call this soon after writing, because the system keeps only its latest reason. */
    void check() const
    {
        if (!stream)
        {
            throw_file_error("Cannot write the file", path);
        }
    }

    /** A full disk may show up only here, when the last lines are written. */
    void close()
    {
        stream.close();
        check();
    }
};

/**
 * Let `write(path)` create the file and its companions under a temporary name.
 *
 * A failure leaves no partial file behind, and existing files stay as they were.
 */
void save_csv(const std::filesystem::path &path, csv_options options, const auto &write)
{
    const unfinished_file file(path, options.overwrite, {csv_schema::run_file, csv_schema::diagnostics_file});
    const auto save = [&] {
        write(file.path());
        file.finish();
    };
    astro::detail::cleanup_on_failure(save, [&] { file.remove(); });
}
} // namespace detail
} // namespace io
