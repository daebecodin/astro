/** @file
 * Read FITS tables by the names and units that CSV files use as well.
 */
#pragma once

#include "fits_file.h"
#include "io/namespaces.h"
#include "io/tables/columns.h"
#include "io/tables/table.h"
#include "math/concepts.h"
#include "math/numeric/numerical.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <format>
#include <optional>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace io::detail
{
/** FITS names are written in capital letters, such as VX or SOLVER_RTOL. */
[[nodiscard]] inline std::string fits_name(std::string_view name)
{
    const auto upper = [](unsigned char letter) { return static_cast<char>(std::toupper(letter)); };
    return name | std::views::transform(upper) | std::ranges::to<std::string>();
}

/** The FITS standard has other symbols for some units, and other programs know only those. */
struct unit_spelling
{
    std::string_view common, fits;
};
inline constexpr std::array unit_spellings{unit_spelling{"Msun", "solMass"}, unit_spelling{"day", "d"},
                                           unit_spelling{"ly", "lyr"}};

/** Write a unit as FITS does: "Msun" gives "solMass", and "AU/day" gives "AU/d". */
[[nodiscard]] inline std::string to_fits_unit(std::string_view unit)
{
    if (const auto slash = unit.find('/'); slash != std::string_view::npos)
    {
        return to_fits_unit(unit.substr(0, slash)) + "/" + to_fits_unit(unit.substr(slash + 1));
    }
    const auto match = std::ranges::find(unit_spellings, unit, &unit_spelling::common);
    return std::string(match == unit_spellings.end() ? unit : match->fits);
}

/**
 * The reverse of to_fits_unit(). Astropy and others write a ratio as "AU d-1", so this is read too.
 * Units that nobody here knows stay as they are, and the search for the unit then names them.
 */
[[nodiscard]] inline std::string from_fits_unit(std::string_view unit)
{
    if (const auto slash = unit.find('/'); slash != std::string_view::npos)
    {
        return from_fits_unit(unit.substr(0, slash)) + "/" + from_fits_unit(unit.substr(slash + 1));
    }
    const auto space = unit.find(' ');
    const auto minus = unit.rfind('-');
    if (space != std::string_view::npos && minus != std::string_view::npos && minus > space)
    {
        const auto power = unit.substr(minus + 1);
        return from_fits_unit(unit.substr(0, space)) + "/" +
               from_fits_unit(trimmed(unit.substr(space, minus - space))) + std::string(power == "1" ? "" : power);
    }
    const auto match = std::ranges::find(unit_spellings, unit, &unit_spelling::fits);
    return std::string(match == unit_spellings.end() ? unit : match->common);
}

/** FITS fills texts with spaces, so spaces at the end mean nothing. An empty text is a single space. */
[[nodiscard]] inline std::string without_padding(std::string_view text)
{
    return std::string(text.substr(0, text.find_last_not_of(' ') + 1));
}

/** The labelled columns of a FITS table. For problems it also knows the current row. */
class fits_table : public table
{
    std::filesystem::path path_;
    std::string name_;
    std::vector<std::string> labels_;

  protected:
    std::size_t row_ = 0; /**< Counted from one, as FITS viewers do. Zero is the head of the table. */

  public:
    fits_table(const fits_file &file, const char *name) : path_(file.path()), name_(name)
    {
        const auto &hdu = file.table(name);
        for (long i = 0; const auto &column : hdu.columns().read_all_names())
        {
            const auto lower = [](unsigned char letter) { return static_cast<char>(std::tolower(letter)); };
            const auto key = std::format("TUNIT{}", ++i);
            const auto unit = hdu.header().has(key) ? hdu.header().parse<std::string>(key).value : "";
            labels_.push_back(column_label(column | std::views::transform(lower) | std::ranges::to<std::string>(),
                                           from_fits_unit(trimmed(unit))));
        }
    }

    /** The columns with the names and units of a CSV file: "VX" in "km/s" gives "vx [km/s]". */
    [[nodiscard]] const std::vector<std::string> &labels() const
    {
        return labels_;
    }

    [[nodiscard]] std::size_t line() const
    {
        return row_;
    }

    [[noreturn]] void fail(std::string_view problem, std::optional<std::size_t> column = {}) const
    {
        const auto row = row_ ? std::format(", row {}", row_) : "";
        const auto place = column ? std::format(", column '{}'", labels_[*column]) : "";
        throw std::invalid_argument(std::format("{}, table {}{}{}: {}", path_.string(), name_, row, place, problem));
    }
};

/** The table PARTICLES, one row after another. It is small, so all of it is in memory. */
template <math::floating_point R> class fits_particles : public fits_table
{
    std::size_t rows_;
    std::vector<std::uint64_t> ids_;
    std::vector<std::string> names_;
    std::vector<std::vector<R>> numbers_; /**< Empty for the ID and the name. */

  public:
    explicit fits_particles(const fits_file &file) : fits_table(file, fits_schema::particles)
    {
        const auto &columns = file.table(fits_schema::particles).columns();
        rows_ = static_cast<std::size_t>(columns.read_row_count());
        numbers_.resize(labels().size());
        const auto names = columns.read_all_names();
        const auto read = [&]<class T>(std::size_t i, std::vector<T> &values) {
            values = columns.template read<T>(names[i]).container();
            if (values.size() != rows_)
            {
                fail("Expected one value for each particle", i);
            }
        };
        for (std::size_t i = 0; i < names.size(); ++i)
        {
            const auto name = column_name(labels()[i]);
            in_column(i, [&] {
                if (name == table_schema::id)
                {
                    read(i, ids_);
                }
                else if (name == table_schema::name)
                {
                    read(i, names_);
                }
                else
                {
                    read(i, numbers_[i]);
                }
            });
        }
        std::ranges::transform(names_, names_.begin(), without_padding);
    }

    [[nodiscard]] std::size_t size() const noexcept
    {
        return rows_;
    }

    bool next()
    {
        if (row_ == rows_)
        {
            return false;
        }
        ++row_;
        return true;
    }

    /** The name in the current row. No other column has a text. */
    [[nodiscard]] std::string_view text(std::size_t) const
    {
        return names_[row_ - 1];
    }

    template <std::same_as<R> T> [[nodiscard]] T number(std::size_t column) const
    {
        const auto value = numbers_[column][row_ - 1];
        astro::throw_if(!astro::numeric::finite(value), "The value is not a finite number");
        return value;
    }

    /** The ID is the only whole number in this table. */
    template <std::same_as<std::size_t> T> [[nodiscard]] T number(std::size_t) const
    {
        astro::throw_if(!std::in_range<T>(ids_[row_ - 1]), "Particle ID exceeds platform limits");
        return static_cast<T>(ids_[row_ - 1]);
    }
};
} // namespace io::detail
