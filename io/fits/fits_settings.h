/** @file
 * The settings of a run as a FITS table with one row: SOLVER_NAME, SOLVER_RTOL and so on.
 *
 * Numbers in the header of a FITS file are texts that can lose their last digit. A table keeps them exact.
 */
#pragma once

#include "fits_file.h"
#include "fits_table.h"
#include "io/namespaces.h"
#include "io/run_fields.h"
#include "io/text.h"
#include "math/throw_if.h"

#include <cstddef>
#include <cstdint>
#include <format>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace io::detail
{
/** The column of a setting: "solver" and "rtol" give "SOLVER_RTOL". */
[[nodiscard]] inline std::string fits_setting(std::string_view group, std::string_view key)
{
    return fits_name(std::format("{}_{}", group, readable_key(key)));
}

/** Write one group of settings. The first time adds the columns, and later calls replace the values. */
struct fits_setting_writer
{
    static constexpr bool reading = false;
    const elefits::BintableColumns &columns;
    std::string_view group;

    void store(std::string_view key, const auto &column) const
    {
        if (columns.has(fits_setting(group, key)))
        {
            columns.write(column);
        }
        else
        {
            columns.append(column);
        }
    }

    /** A column cannot be added later, so optional values are always written. */
    [[nodiscard]] bool contains(std::string_view) const
    {
        return true;
    }

    /** All values of a list go into the same row. */
    template <class T> void operator()(std::string_view key, const std::vector<T> &values) const
    {
        store(key, fits_column(fits_setting(group, key), "", values.size(), values));
    }
    void operator()(std::string_view key, const std::string &text) const
    {
        store(key, fits_column(fits_setting(group, key), std::vector{text}));
    }
    void operator()(std::string_view key, long double value) const
    {
        (*this)(key, exact_parts(value));
    }
    void operator()(std::string_view key, bool value) const
    {
        (*this)(key, std::vector{std::uint8_t{value}});
    }
    void operator()(std::string_view key, std::size_t value) const
    {
        (*this)(key, std::vector{std::uint64_t{value}});
    }
    void operator()(std::string_view key, double value) const
    {
        (*this)(key, std::vector{value});
    }
    void operator()(std::string_view key, float value) const
    {
        (*this)(key, std::vector{value});
    }
};

/** Read one group of settings. */
struct fits_setting_reader
{
    static constexpr bool reading = true;
    const elefits::BintableColumns &columns;
    std::string_view group;

    [[nodiscard]] bool contains(std::string_view key) const
    {
        return columns.has(fits_setting(group, key));
    }

    template <class T> [[nodiscard]] std::vector<T> values(std::string_view key) const
    {
        const auto name = fits_setting(group, key);
        if (!columns.has(name))
        {
            throw std::invalid_argument(std::format("Missing setting '{}' in the table {}", name, fits_schema::run));
        }
        return columns.read<T>(name).container();
    }

    template <class T> [[nodiscard]] T single(std::string_view key) const
    {
        const auto all = values<T>(key);
        if (all.size() != 1)
        {
            throw std::invalid_argument(std::format("Expected one value for '{}'", fits_setting(group, key)));
        }
        return all.front();
    }

    template <math::floating_point R> void operator()(std::string_view key, std::vector<R> &list) const
    {
        list = values<R>(key);
    }
    void operator()(std::string_view key, std::string &text) const
    {
        text = without_trailing_spaces(single<std::string>(key));
    }
    void operator()(std::string_view key, long double &value) const
    {
        value = sum_of_parts(values<double>(key));
    }
    void operator()(std::string_view key, bool &value) const
    {
        const auto number = single<std::uint8_t>(key);
        astro::throw_if(number > 1, "Invalid recording flag");
        value = number == 1;
    }
    void operator()(std::string_view key, std::size_t &value) const
    {
        const auto number = single<std::uint64_t>(key);
        astro::throw_if(!std::in_range<std::size_t>(number), "A count exceeds platform limits");
        value = static_cast<std::size_t>(number);
    }
    template <math::floating_point R> void operator()(std::string_view key, R &value) const
    {
        value = single<R>(key);
    }
};
} // namespace io::detail
