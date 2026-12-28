/** @file
 * The settings of a run as a CSV file with one line per setting: `solver.rtol,1e-10`.
 */
#pragma once

#include "core/simulation/recording/metadata.h"
#include "csv_reader.h"
#include "csv_writer.h"
#include "io/namespaces.h"
#include "io/run_fields.h"

#include <cstddef>
#include <filesystem>
#include <format>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

/** Names in a settings file. Changing one makes older files unreadable. */
namespace io::csv_schema
{
inline constexpr std::string_view setting = "setting";
inline constexpr std::string_view value = "value";
} // namespace io::csv_schema

namespace io::detail
{
/* setting_text() writes a value and parse_setting() reads the same one again. */

[[nodiscard]] inline std::string setting_text(const std::string &value)
{
    return value;
}

[[nodiscard]] inline std::string setting_text(bool value)
{
    return value ? "true" : "false";
}

template <math::arithmetic T> [[nodiscard]] std::string setting_text(T value)
{
    return exact_text(value);
}

/** A list has spaces between its numbers. */
template <math::floating_point R> [[nodiscard]] std::string setting_text(const std::vector<R> &values)
{
    std::string text;
    for (const auto value : values)
    {
        text += (text.empty() ? "" : " ") + exact_text(value);
    }
    return text;
}

[[nodiscard]] inline std::string setting_text(long double value)
{
    return setting_text(exact_parts(value));
}

template <math::arithmetic T> void parse_setting(std::string_view text, T &value)
{
    value = parse_number<T>(text);
}

inline void parse_setting(std::string_view text, std::string &value)
{
    value = text;
}

inline void parse_setting(std::string_view text, bool &value)
{
    value = text == setting_text(true);
    if (!value && text != setting_text(false))
    {
        throw std::invalid_argument(std::format("'{}' is neither true nor false", text));
    }
}

template <math::floating_point R> void parse_setting(std::string_view text, std::vector<R> &values)
{
    const auto parse = [](auto &&part) { return parse_number<R>(std::string_view(part)); };
    values = text | std::views::split(' ') | std::views::transform(parse) | std::ranges::to<std::vector>();
}

inline void parse_setting(std::string_view text, long double &value)
{
    std::vector<double> parts;
    parse_setting(text, parts);
    value = sum_of_parts(parts);
}

/** The full name of a setting, such as "solver.rtol". */
[[nodiscard]] inline std::string setting_name(std::string_view group, std::string_view key)
{
    return std::format("{}.{}", group, readable_key(key));
}

/** Write one group of settings. See run_fields.h for how it is used. */
template <class Rows> struct setting_writer
{
    static constexpr bool reading = false;
    Rows &rows;
    std::string_view group;

    [[nodiscard]] bool contains(std::string_view) const
    {
        return false;
    }
    void operator()(std::string_view key, const auto &value) const
    {
        rows.write_row(setting_name(group, key), setting_text(value));
    }
};
template <class Rows> setting_writer(Rows &, std::string_view) -> setting_writer<Rows>;

/** All lines of a settings file, found by name. */
class settings_file
{
    struct entry
    {
        std::string text;
        std::size_t line;
    };
    std::filesystem::path path_;
    std::unordered_map<std::string, entry> entries_;

  public:
    explicit settings_file(const std::filesystem::path &path) : path_(path)
    {
        csv_reader file(path);
        const auto setting = file.require(csv_schema::setting);
        const auto value = file.require(csv_schema::value);
        while (file.next())
        {
            const auto [known, is_new] =
                entries_.try_emplace(std::string(file.text(setting)), std::string(file.text(value)), file.line());
            if (!is_new)
            {
                file.fail(std::format("'{}' is already set in line {}", known->first, known->second.line));
            }
        }
    }

    [[nodiscard]] bool contains(const std::string &name) const
    {
        return entries_.contains(name);
    }

    /** Read one setting. A problem names the file, the line and the setting. */
    void read(const std::string &name, auto &value) const
    {
        const auto match = entries_.find(name);
        if (match == entries_.end())
        {
            throw std::invalid_argument(std::format("{}: Missing setting '{}'", path_.string(), name));
        }
        const auto &[text, line] = match->second;
        try
        {
            parse_setting(text, value);
        }
        catch (const std::invalid_argument &error)
        {
            throw std::invalid_argument(
                std::format("{}, line {}, setting '{}': {}", path_.string(), line, name, error.what()));
        }
    }
};

/** Read one group of settings. */
struct setting_reader
{
    static constexpr bool reading = true;
    const settings_file &file;
    std::string_view group;

    [[nodiscard]] bool contains(std::string_view key) const
    {
        return file.contains(setting_name(group, key));
    }
    void operator()(std::string_view key, auto &value) const
    {
        file.read(setting_name(group, key), value);
    }
};

/** Write the settings and counters of a run. Its particles are in the file with the frames. */
template <math::floating_point R> void write_run(const std::filesystem::path &path, const nbody::run_metadata<R> &run)
{
    text_file file(path);
    {
        auto rows = row_writer(file.stream);
        rows.write_row(csv_schema::setting, csv_schema::value);
        const auto group = [&](std::string_view name) { return setting_writer{rows, name}; };
        group(group_name::recording)("number_type", std::string(number_type<R>));
        visit_run_fields(group, *run.settings, run);
    }
    file.close();
}

/** What a settings file holds. Without the particles, the settings are not complete yet. */
template <math::floating_point R> struct saved_settings
{
    nbody::run_settings<R> settings{};
    nbody::run_metadata<R> run{};
    std::string number_type;
};

template <math::floating_point R> [[nodiscard]] saved_settings<R> read_run(const std::filesystem::path &path)
{
    const settings_file file(path);
    saved_settings<R> result;
    auto &[settings, run, type] = result;
    const auto group = [&](std::string_view name) { return setting_reader{file, name}; };
    group(group_name::recording)("number_type", type);
    visit_run_fields(group, settings, run);
    return result;
}
} // namespace io::detail
