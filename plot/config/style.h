/** @file
 * Compose optional stroke and marker properties without mutating shared samples.
 */
#pragma once

#include "color.h"
#include "../detail/validation.h"
#include "marker.h"
#include "pattern.h"
#include <concepts>
#include <utility>

#include <cmath>
#include <optional>
#include <stdexcept>

namespace plots
{
    /** Reusable appearance. Unspecified properties inherit from the underlying dataset. */
    class style
    {
        public:
            /// Choose a preset stroke pattern in screen pixels.
            constexpr style& pattern(plots::pattern value) noexcept
            {
                pattern_ = value;
                return *this;
            }

            /// Set a uniform stroke or point color.
            constexpr style& color(rgb value) noexcept
            {
                color_ = value;
                return *this;
            }

            /// Set a positive stroke width in pixels.
            constexpr style& width(float pixels)
            {
                if (!detail::positive(pixels))
                    throw std::invalid_argument("Line width must be finite and positive");
                width_ = pixels;
                return *this;
            }

            /// Set opacity between zero and one, inclusive.
            constexpr style& opacity(float value)
            {
                if (!detail::unit_interval(value))
                    throw std::invalid_argument("Opacity must be between 0 and 1");
                opacity_ = value;
                return *this;
            }

            /// Choose a marker shape and optional radius in pixels.
            constexpr style& marker(plots::marker shape) noexcept
            {
                shape_ = shape;
                return *this;
            }

            /// Choose a marker shape and optional radius in pixels.
            constexpr style& marker(plots::marker shape, float radius)
            {
                return marker_size(radius).marker(shape);
            }

            /// Set a positive marker radius in pixels.
            constexpr style& marker_size(float radius)
            {
                if (!detail::positive(radius))
                    throw std::invalid_argument("Marker radius must be finite and positive");
                radius_ = radius;
                return *this;
            }

            /// Give marker fill and outline the same color.
            constexpr style& marker_color(rgb value) noexcept
            {
                marker_fill(value);
                marker_edge(value);
                return *this;
            }

            /// Set the interior color of closed markers.
            constexpr style& marker_fill(rgb value) noexcept
            {
                fill_ = value;
                hollow_ = false;
                return *this;
            }

            /// Set the outline color of markers.
            constexpr style& marker_edge(rgb value) noexcept
            {
                edge_ = value;
                return *this;
            }

            /// Suppress the fill of closed marker shapes.
            constexpr style& hollow(bool value = true) noexcept
            {
                hollow_ = value;
                return *this;
            }

            /// Set a positive marker outline width in pixels.
            constexpr style& marker_width(float value)
            {
                if (!detail::positive(value))
                    throw std::invalid_argument("Marker width must be finite and positive");
                marker_width_ = value;
                return *this;
            }

            /// Override the opacity inherited by markers.
            constexpr style& marker_opacity(float value)
            {
                if (!detail::unit_interval(value))
                    throw std::invalid_argument("Marker opacity must be between 0 and 1");
                marker_opacity_ = value;
                return *this;
            }

            /** Sample indices are offset + k * interval, starting at k = 0. */
            constexpr style& marker_every(std::integral auto interval)
            {
                if (!std::in_range<int>(interval) || interval <= 0)
                    throw std::invalid_argument("Marker interval must be a positive sample count");
                interval_ = static_cast<int>(interval);
                return *this;
            }

            /// Start drawing markers at this zero-based sample index.
            constexpr style& marker_offset(std::integral auto offset)
            {
                if (!std::in_range<int>(offset) || offset < 0)
                    throw std::invalid_argument("Marker offset must be a nonnegative sample index");
                offset_ = static_cast<int>(offset);
                return *this;
            }

            /// Return the configured stroke pattern.
            [[nodiscard]] constexpr auto pattern() const noexcept { return pattern_; }
            /// Return the configured marker fill color.
            [[nodiscard]] constexpr auto marker_fill() const noexcept { return fill_; }
            /// Return the configured marker edge color.
            [[nodiscard]] constexpr auto marker_edge() const noexcept { return edge_; }
            /// Return the configured marker edge width in pixels.
            [[nodiscard]] constexpr auto marker_width() const noexcept { return marker_width_; }
            /// Return the configured marker opacity.
            [[nodiscard]] constexpr auto marker_opacity() const noexcept { return marker_opacity_; }
            /// Return the configured marker interval in samples.
            [[nodiscard]] constexpr auto marker_every() const noexcept { return interval_; }
            /// Return the configured first marker index.
            [[nodiscard]] constexpr auto marker_offset() const noexcept { return offset_; }
            /// Check whether closed markers omit their interior.
            [[nodiscard]] constexpr bool is_hollow() const noexcept { return hollow_.value_or(false); }
            /// Return the configured color.
            [[nodiscard]] constexpr auto color() const noexcept { return color_; }
            /// Return the configured stroke width in pixels.
            [[nodiscard]] constexpr auto width() const noexcept { return width_; }
            /// Return the configured opacity.
            [[nodiscard]] constexpr auto opacity() const noexcept { return opacity_; }
            /// Return the configured marker shape.
            [[nodiscard]] constexpr auto marker() const noexcept { return shape_; }
            /// Return the configured marker radius in pixels.
            [[nodiscard]] constexpr auto marker_size() const noexcept { return radius_; }
            /// Return the configured common color when marker fill and edge agree.
            [[nodiscard]] constexpr auto marker_color() const noexcept { return fill_ == edge_ ? fill_ : std::nullopt; }

            /** Apply only explicitly configured properties, including zero opacity. */
            constexpr void apply(const style& overrides) noexcept
            {
                const auto& [color, width, opacity, shape, radius, pattern, fill, edge,
                             marker_width, marker_opacity, interval, offset, hollow] = overrides;
                if (color) color_ = color;
                if (width) width_ = width;
                if (opacity) opacity_ = opacity;
                if (shape) shape_ = shape;
                if (radius) radius_ = radius;
                if (pattern) pattern_ = pattern;
                if (fill) fill_ = fill;
                if (edge) edge_ = edge;
                if (marker_width) marker_width_ = marker_width;
                if (marker_opacity) marker_opacity_ = marker_opacity;
                if (interval) interval_ = interval;
                if (offset) offset_ = offset;
                if (hollow) hollow_ = hollow;
            }

        private:
            std::optional<rgb> color_;
            std::optional<float> width_, opacity_;
            std::optional<plots::marker> shape_;
            std::optional<float> radius_;
            std::optional<plots::pattern> pattern_;
            std::optional<rgb> fill_, edge_;
            std::optional<float> marker_width_, marker_opacity_;
            std::optional<int> interval_, offset_;
            std::optional<bool> hollow_;
    };
}
