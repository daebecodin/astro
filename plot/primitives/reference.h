/** @file
 * Define reusable axis-aligned lines and planes with optional legend entries.
 */
#pragma once

#include "../config/style.h"

#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <utility>

namespace plots
{
    namespace detail
    {
        struct guide
        {
            std::size_t axis;
            double value;
            std::string label;
            plots::style appearance;
            bool in_legend{};
        };
    }

    /** A constant data coordinate spanning the visible perpendicular axis. */
    template<std::size_t axis>
        requires (axis < 2)
    class reference
    {
        public:
            /// Construct a constant-coordinate guide in data units.
            explicit reference(double value, std::string label = {}, style appearance = {})
                : line_{axis, value, std::move(label), appearance}
            {
                const auto& [dimension, coordinate, text, ink, show] = line_;
                if (!std::isfinite(value) || text.contains('\0'))
                    throw std::invalid_argument("Expected a finite reference and a valid label");
            }
            /// Construct a constant-coordinate guide in data units.
            reference(double value, style appearance) : reference(value, {}, appearance) {}

            /// Include this named reference in the legend when enabled.
            reference& legend(bool enabled = true)
            {
                auto& [dimension, coordinate, text, ink, show] = line_;
                if (enabled && text.empty()) throw std::invalid_argument("Name a reference before adding it to the legend");
                show = enabled;
                return *this;
            }

            /// Transfer the reference and its styling into the figure.
            [[nodiscard]] detail::guide data() && { return std::move(line_); }

        private:
            detail::guide line_;
    };
    using hline = reference<1>;
    using vline = reference<0>;
}
