/** @file
 * Resolve named series, units, scaling and explicit overrides into display axes.
 */
#pragma once

#include "format.h"
#include "../data/series.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <stdexcept>

namespace plots
{
    enum class scale { linear, logarithmic, symlog };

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
        struct axis_options
        {
            std::optional<bool> fit;
            bool invert{};
            std::optional<limits> bounds, zoom;
            std::shared_ptr<const tick_set> ticks;
            std::optional<tick_format> numbers;
        };

        /// Validate increasing finite bounds and any positive-domain constraint.
        inline limits checked_range(double lo, double hi, bool positive)
        {
            if (!valid_range(lo, hi, positive))
                throw std::invalid_argument("Expected increasing finite bounds in the axis domain");
            return {lo, hi};
        }

        /** Resolve labels when building a figure so redraws never inspect series metadata. */
        struct axis_state
        {
            /// Start with a coordinate label until the first named series is added.
            explicit axis_state(std::string fallback)
                : display{fallback}, fallback(std::move(fallback)) {}

            axis display;
            std::string fallback, name, unit;
            bool manual{}, grouped{}, mixed{};

            /// Borrow the resolved axis for the renderer.
            [[nodiscard]] const axis& settings() const noexcept { return display; }
            /// Return the resolved quantity name without its unit suffix.
            [[nodiscard]] const std::string& quantity() const noexcept { return name; }

            /// Check whether coordinates use the untransformed scale.
            [[nodiscard]] bool linear() const noexcept
            {
                const auto& [label, range, scaling] = display;
                return scaling == scale::linear;
            }

            /// Check whether every coordinate must be strictly positive.
            [[nodiscard]] bool logarithmic() const noexcept
            {
                const auto& [label, range, scaling] = display;
                return scaling == scale::logarithmic;
            }

            /// Select the symmetric log transform, allowing zero and signed values.
            void set_symlog() noexcept
            {
                auto& [label, range, scaling] = display;
                scaling = scale::symlog;
            }

            /// Select the positive log transform after checking existing data.
            void set_logarithmic() noexcept
            {
                auto& [label, range, scaling] = display;
                scaling = scale::logarithmic;
            }

            /// Merge series metadata while preserving explicit axis labels.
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

            /// Prefer the group name and suppress ambiguous names across different quantities.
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

            /// Combine the inferred quantity and unit, falling back to the coordinate name.
            [[nodiscard]] std::string automatic_label() const
            {
                if (name.empty()) return unit.empty() ? fallback : unit;
                return unit.empty() ? name : name + " (" + unit + ")";
            }

            /// Replace the displayed axis label and suppress later inference.
            void set_label(std::string text)
            {
                auto& [label, range, scaling] = display;
                label = std::move(text);
                manual = true;
            }

            /// Validate and store ordered limits in the current scale domain.
            void set_limits(double lower, double upper)
            {
                auto& [label, range, scaling] = display;
                if (!valid_range(lower, upper, scaling == scale::logarithmic))
                    throw std::invalid_argument("Expected finite increasing limits, positive for log axes");
                range = limits{lower, upper};
            }

            /// Reject nonpositive or nonfinite coordinates before enabling logarithmic scaling.
            static void check_positive(samples values)
            {
                if (!std::ranges::all_of(values, detail::positive<double>))
                    throw std::invalid_argument("Log axes require finite positive samples");
            }
        };
    }
}
