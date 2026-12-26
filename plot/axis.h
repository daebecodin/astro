#pragma once

#include "data/series.h"

#include <algorithm>
#include <cmath>
#include <optional>
#include <stdexcept>

namespace plots
{
    enum class scale { linear, logarithmic };

    struct limits
    {
        double lower, upper;
    };

    /** Resolved settings consumed directly by either backend. */
    struct axis
    {
        std::string label;
        std::optional<limits> range{};
        scale scaling = scale::linear;
    };

    namespace detail
    {
        /** Resolve labels when building a figure so redraws never inspect series metadata. */
        struct axis_state
        {
            explicit axis_state(std::string fallback)
                : display{fallback}, fallback(std::move(fallback)) {}

            axis display;
            std::string fallback, name, unit;
            bool manual{}, grouped{}, mixed{};

            [[nodiscard]] const axis& settings() const noexcept { return display; }
            [[nodiscard]] const std::string& quantity() const noexcept { return name; }

            [[nodiscard]] bool logarithmic() const noexcept
            {
                const auto& [label, range, scaling] = display;
                return scaling == scale::logarithmic;
            }

            void set_logarithmic() noexcept
            {
                auto& [label, range, scaling] = display;
                scaling = scale::logarithmic;
            }

            void inherit(const series& source, const std::string& group_name = {})
            {
                auto& [label, range, scaling] = display;
                const auto [source_name, source_unit] = source.labels();
                if (scaling == scale::logarithmic) check_positive(source.values());
                if (!unit.empty() && !source_unit.empty() && unit != source_unit)
                    throw std::invalid_argument("Convert series to the same unit before overlaying them");
                if (unit.empty()) unit = source_unit;
                merge_name(source_name, group_name);
                if (!manual) label = automatic_label();
            }

            void merge_name(const std::string& series_name, const std::string& group_name)
            {
                if (!group_name.empty() && !grouped)
                {
                    grouped = true;
                    mixed = false;
                    name = group_name;
                    return;
                }
                if (grouped && group_name.empty()) return;
                const auto& candidate = grouped ? group_name : series_name;
                if (candidate.empty() || mixed) return;
                if (!name.empty() && name != candidate) mixed = true;
                name = mixed ? "" : candidate;
            }

            [[nodiscard]] std::string automatic_label() const
            {
                if (name.empty()) return unit.empty() ? fallback : unit;
                return unit.empty() ? name : name + " (" + unit + ")";
            }

            void set_label(std::string text)
            {
                auto& [label, range, scaling] = display;
                label = std::move(text);
                manual = true;
            }

            void set_limits(double lower, double upper)
            {
                auto& [label, range, scaling] = display;
                const bool valid = std::isfinite(lower) && std::isfinite(upper) && lower < upper;
                if (!valid || (scaling == scale::logarithmic && lower <= 0))
                    throw std::invalid_argument("Expected finite increasing limits, positive for log axes");
                range = limits{lower, upper};
            }

            static void check_positive(samples values)
            {
                const auto positive = [](double x) { return std::isfinite(x) && x > 0; };
                if (!std::ranges::all_of(values, positive))
                    throw std::invalid_argument("Log axes require finite positive samples");
            }
        };
    }
}
