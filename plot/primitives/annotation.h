/** @file
 * Attach styled text to Cartesian coordinates and optional playback intervals.
 */
#pragma once

#include "../config/text_style.h"
#include <string>
#include <utility>

namespace plots
{
    namespace detail
    {
        /** Dimension-independent storage after insertion into a figure. */
        struct note
        {
            std::array<double, 3> position;
            std::string text;
            text_style appearance;
            std::optional<double> start{}, end{};

            /// Check whether the playhead falls in the inclusive visibility interval.
            [[nodiscard]] constexpr bool visible(std::optional<double> time) const noexcept
            {
                return !time || ((!start || *time >= *start) && (!end || *time <= *end));
            }

            /// Reject nonpositive or nonfinite coordinates before enabling logarithmic scaling.
            void check_positive(std::size_t axis) const
            {
                if (position[axis] <= 0)
                    throw std::invalid_argument("Log axes require positive annotation coordinates");
            }
        };
    }

    /** A reusable label anchored in data coordinates, optionally limited to a time interval. */
    template<int dimensions>
        requires (dimensions == 2 || dimensions == 3)
    class annotation
    {
        public:
            /// Attach nonempty text and optional styling to a finite coordinate.
            annotation(double x, double y, std::string text, text_style appearance = {})
                requires (dimensions == 2)
                : annotation({x, y, 0}, std::move(text), appearance) {}

            /// Attach nonempty text and optional styling to a finite coordinate.
            annotation(double x, double y, double z, std::string text, text_style appearance = {})
                requires (dimensions == 3)
                : annotation({x, y, z}, std::move(text), appearance) {}

            /** Include the starting timestamp, in the units of the playback series. */
            annotation& from(double time)
            {
                auto& [position, text, appearance, start, end] = note_;
                if (!std::isfinite(time) || (end && time > *end))
                    throw std::invalid_argument("Expected a finite start at or before the end");
                start = time;
                return *this;
            }

            /** Include the ending timestamp, in the units of the playback series. */
            annotation& until(double time)
            {
                auto& [position, text, appearance, start, end] = note_;
                if (!std::isfinite(time) || (start && time < *start))
                    throw std::invalid_argument("Expected a finite end at or after the start");
                end = time;
                return *this;
            }

            /// Access the stored annotation and its display settings.
            [[nodiscard]] const detail::note& data() const & noexcept { return note_; }
            /// Access the stored annotation and its display settings.
            [[nodiscard]] detail::note data() && noexcept { return std::move(note_); }

        private:
            /// Attach nonempty text and optional styling to a finite coordinate.
            annotation(std::array<double, 3> coordinates, std::string label, text_style style)
                : note_{coordinates, std::move(label), style}
            {
                const auto& [position, text, appearance, start, end] = note_;
                const auto& [x, y, z] = position;
                const bool finite = std::isfinite(x) && std::isfinite(y) && std::isfinite(z);
                if (!finite || text.empty() || text.contains('\0'))
                    throw std::invalid_argument("Expected finite coordinates and nonempty annotation text without nulls");
            }

            detail::note note_;
    };

    /// Deduce two dimensions from the coordinate arguments.
    annotation(double, double, std::string, text_style = {}) -> annotation<2>;
    /// Deduce three dimensions from the coordinate arguments.
    annotation(double, double, double, std::string, text_style = {}) -> annotation<3>;
}
