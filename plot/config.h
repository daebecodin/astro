/** @file
 * Configure themes, input, tick labels, numeric formatting and legend layout.
 */
#pragma once

#include "axis.h"
#include <array>
#include <limits>
#include <tuple>

namespace plots
{
    /** Copy a preset and override only the desired properties. Dimensions are in pixels. */
    struct theme
    {
        rgb window{19,21,26}, frame{28,31,38}, plot{20,23,29}, border{73,80,93};
        rgb grid{52,58,69}, axis{179,187,201}, ticks{135,146,165}, title{242,245,250};
        rgb text{224,229,237}, legend{32,36,44}, legend_border{76,84,98}, tooltip{36,40,49};
        rgb accent{96,171,240}, selection{255,198,86}, button{54,81,110};
        std::array<rgb, 8> cycle{{{105,180,255},{255,168,90},{94,210,161},{239,120,145},
                                  {182,152,255},{242,210,105},{95,221,231},{240,152,218}}};
        float padding{8}, spacing{6}, thickness{1}, rounding{3};
        static const theme dark;
        /// Return the surrounding canvas color.
        [[nodiscard]] auto window_color() const noexcept { return window; }
        /// Borrow the legend fill and outline colors.
        [[nodiscard]] auto legend_colors() const noexcept { return std::tie(legend, legend_border); }
        /// Borrow the default sequence for unstyled datasets.
        [[nodiscard]] const auto& series_colors() const noexcept { return cycle; }
        /// Require finite nonnegative spacing, thickness and rounding.
        void validate() const
        {
            for (float value : {padding, spacing, thickness, rounding})
                if (!detail::nonnegative(value))
                    throw std::invalid_argument("Expected nonnegative finite theme dimensions");
        }
    };
    inline constexpr theme theme::dark{};

    /** Session defaults. No ImGui, ImPlot or SDL types cross this boundary. */
    struct config
    {
        bool interface{};
        std::optional<bool> playback{}, overlay{};
        bool grid{true}, legend{true}, mouse_coordinates{true}, pan{true}, zoom{true}, rotation{true};
        bool title{true}, labels{true}, ticks{true}, tick_labels{true}, clip{true}, menus{true}, input{true};
        bool canvas{};
        plots::theme theme{plots::theme::dark};
        std::string font{};

        /// Borrow the standalone font path, empty for the built-in font.
        [[nodiscard]] const auto& font_path() const noexcept { return font; }
        /// Resolve a pane override and suppress the grid in canvas mode.
        [[nodiscard]] bool show_grid(std::optional<bool> local) const noexcept { return !canvas && local.value_or(grid); }
        /// Borrow the axis label, tick and canvas visibility settings.
        [[nodiscard]] auto decorations() const noexcept { return std::tie(labels, ticks, tick_labels, canvas); }
        /// Borrow the backend-neutral interaction and decoration flags.
        [[nodiscard]] auto plot_flags() const noexcept
        {
            return std::tie(mouse_coordinates, pan, zoom, rotation, title, clip, menus, input, canvas);
        }
        /// Borrow editable session settings for the built-in controls.
        [[nodiscard]] auto panel_flags() noexcept
        {
            return std::tie(playback, overlay, grid, legend, mouse_coordinates, pan, zoom, rotation,
                            title, labels, ticks, tick_labels, theme);
        }

        /// Resolve playback visibility from the explicit override or interface default.
        [[nodiscard]] bool controls() const noexcept { return playback.value_or(interface); }
        /// Resolve point overlay visibility from input and interface settings.
        [[nodiscard]] bool tooltip() const noexcept { return input && overlay.value_or(interface); }
        /// Check whether to display the research interface.
        [[nodiscard]] bool panel() const noexcept { return interface; }
        /// Check whether pointer and keyboard input are enabled.
        [[nodiscard]] bool interactive() const noexcept { return input; }
        /// Check whether pointer input and panning are both enabled.
        [[nodiscard]] bool can_pan() const noexcept { return input && pan; }
        /// Check whether the session permits spatial camera rotation.
        [[nodiscard]] bool can_rotate() const noexcept { return input && rotation; }
        /// Check whether the session permits manual scaling.
        [[nodiscard]] bool can_zoom() const noexcept { return input && zoom; }
        /// Check whether to clip points to the plot rectangle.
        [[nodiscard]] bool clipped() const noexcept { return clip; }
        /// Resolve local and session visibility, including canvas mode.
        [[nodiscard]] bool show_legend(std::optional<bool> local = {}) const noexcept
        {
            return !canvas && local.value_or(legend);
        }
        /// Borrow the session theme for this drawing pass.
        [[nodiscard]] const auto& colors() const noexcept { return theme; }
    };

    enum class position { top_left, top, top_right, left, center, right, bottom_left, bottom, bottom_right };
    enum class format { general, fixed, scientific };

    namespace detail
    {
        /// Validate pixel sizes, optionally accepting zero for spacing.
        inline float pixels(float value, bool zero = false)
        {
            if (!detail::nonnegative(value) || (!zero && value == 0))
                throw std::invalid_argument("Invalid pixel dimension");
            return value;
        }

        struct tick_set
        {
            std::vector<double> values;
            std::vector<std::string> labels;
            bool keep;
            std::vector<const char*> names{};

            // Populate after moving into final shared storage. Labels never mutate.
            /// Cache native string pointers after the owned labels reach their final storage.
            void index_labels()
            {
                for (const auto& label : labels) names.push_back(label.c_str());
            }
            /// Return native tick labels or a null pointer for automatic numbers.
            [[nodiscard]] auto strings() const { return names.empty() ? nullptr : names.data(); }

            /// Validate ordered positions and optional labels for the current axis domain.
            void validate(bool log) const
            {
                if (values.empty() || !std::in_range<int>(values.size()) ||
                    (!labels.empty() && labels.size() != values.size()))
                    throw std::invalid_argument("Expected ticks with matching labels");
                const auto invalid = [](const auto& label) { return label.contains('\0'); };
                if (!increasing(values) || (log && values.front() <= 0) ||
                    std::ranges::any_of(labels, invalid))
                    throw std::invalid_argument("Expected ordered finite ticks and valid labels");
            }
        };

        struct tick_format
        {
            format mode{format::general};
            int precision{6};

            /// Check precision against the decimal round-trip limit for double values.
            void validate() const
            {
                if (precision < 0 || precision > std::numeric_limits<double>::max_digits10)
                    throw std::invalid_argument("Expected precision between 0 and 17");
            }
            /// Return the numeric conversion character corresponding to the requested notation.
            [[nodiscard]] char specifier() const noexcept
            {
                return mode == format::fixed ? 'f' : mode == format::scientific ? 'e' : 'g';
            }
        };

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
    }

    /** Appearance and interaction policy for one pane or a shared matrix legend. */
    class legend
    {
        public:
            /// Anchor the legend relative to the available drawing rectangle.
            constexpr legend& position(plots::position p) noexcept { position_ = p; return *this; }
            /// Arrange legend entries along a row when enabled.
            constexpr legend& horizontal(bool on = true) noexcept { horizontal_ = on; return *this; }
            /// Allow legend clicks to toggle dataset visibility.
            constexpr legend& interactive(bool on = true) noexcept { interactive_ = on; return *this; }
            /// Highlight the corresponding entry on hover.
            constexpr legend& highlight(bool on = true) noexcept { highlight_ = on; return *this; }
            /// Set the background color.
            constexpr legend& background(rgb color) noexcept { background_ = color; return *this; }
            /// Set the border color.
            constexpr legend& border(rgb color) noexcept { border_ = color; return *this; }
            /// Set the inset between the legend edge and its contents in pixels.
            legend& padding(float px) { padding_ = detail::pixels(px, true); return *this; }
            /// Set the gap between legend entries in pixels.
            legend& spacing(float px) { spacing_ = detail::pixels(px, true); return *this; }
            /// Set a positive legend text size in pixels.
            legend& size(float px) { size_ = detail::pixels(px); return *this; }

            /// Return the legend anchor inside its pane.
            [[nodiscard]] constexpr auto location() const { return position_; }
            /// Check whether legend entries are laid out in a row.
            [[nodiscard]] constexpr bool is_horizontal() const { return horizontal_; }
            /// Check whether legend entries respond to clicks.
            [[nodiscard]] constexpr bool is_interactive() const { return interactive_; }
            /// Check whether hover highlighting is enabled.
            [[nodiscard]] constexpr bool highlights() const { return highlight_; }
            /// Return the configured background color.
            [[nodiscard]] constexpr auto background() const { return background_; }
            /// Return the configured outline color.
            [[nodiscard]] constexpr auto border() const { return border_; }
            /// Return the configured inner padding in pixels.
            [[nodiscard]] constexpr float padding() const { return padding_; }
            /// Return the configured spacing in pixels.
            [[nodiscard]] constexpr float spacing() const { return spacing_; }
            /// Return the configured text height in pixels.
            [[nodiscard]] constexpr auto size() const { return size_; }

        private:
            plots::position position_{plots::position::top_right};
            bool horizontal_{}, interactive_{true}, highlight_{true};
            std::optional<rgb> background_, border_;
            float padding_{5}, spacing_{6};
            std::optional<float> size_;
    };
}
