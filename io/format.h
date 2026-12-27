/** @file
 * Format scientific values for a terminal or caller-owned stream.
 */
#pragma once

#include <format>
#include <string_view>
#include <iostream>
#include <print>
#include <stdexcept>

namespace io
{
enum class notation
{
    general,
    fixed,
    scientific
};

/** Digits after the decimal point, or significant digits in general notation, for every report. */
inline constexpr int default_precision = 8;

/** Largest accepted precision, enough to print a 128-bit float and read back the same value. */
inline constexpr int max_precision = 36;

/** Output settings never change stored values or solver precision. */
struct format
{
    int precision = default_precision;
    io::notation notation = notation::general;
    std::ostream *output = &std::cout;

    /// Validate before publishing any headings or starting a reported run.
    std::ostream &stream() const
    {
        if (!output || !*output || precision < 0 || precision > max_precision)
        {
            throw std::invalid_argument(
                std::format("Expected an output stream and precision in [0, {}]", max_precision));
        }
        return *output;
    }

    /// Apply the same precision to one numerical table cell or field.
    auto number(auto value) const
    {
        switch (notation)
        {
        case notation::fixed:
            return std::format("{:.{}f}", value, precision);
        case notation::scientific:
            return std::format("{:.{}e}", value, precision);
        default:
            return std::format("{:.{}g}", value, precision);
        }
    }
};

namespace detail
{
/// Start a distinct report block in the selected destination.
inline void heading(std::ostream &out, std::string_view title)
{
    std::println(out, "{:-<58}\n{}", "", title);
}
} // namespace detail
} // namespace io
