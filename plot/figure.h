/** @file
 * Compose 2D and 3D scientific figures and arrange them into linked matrices.
 */
#pragma once

#include "config/axis.h"
#include "config/config.h"
#include "config/legend.h"
#include "primitives/annotation.h"
#include "primitives/reference.h"
#include "primitives/line.h"
#include "primitives/scatter.h"
#include "data/group.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <functional>
#include <initializer_list>
#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace plots
{
    /** Initial 3D orientation, in degrees. */
    struct view
    {
        double elevation{22.5};
        double azimuth{-45};
    };

    namespace detail { class controls; }

    struct focus_target
    {
        std::size_t index;
        double radius;
    };

    /** A completed figure owns its series. Matrices can store either dimension by value. */
    class figure
    {
        public:
            template<int dimensions>
                requires (dimensions == 2 || dimensions == 3)
            class builder;

            /// Start a planar figure with independent X and Y coordinates.
            [[nodiscard]] static builder<2> xy();
            /// Start a spatial figure with the requested initial view angles in degrees.
            [[nodiscard]] static builder<3> xyz(view initial = {});

            /// Borrow the resolved X axis settings.
            [[nodiscard]] const axis& xaxis() const
            {
                const auto& [x, y, z] = axes_;
                return x.settings();
            }
            /// Borrow the resolved Y axis settings.
            [[nodiscard]] const axis& yaxis() const
            {
                const auto& [x, y, z] = axes_;
                return y.settings();
            }
            /// Borrow the resolved Z axis settings.
            [[nodiscard]] const axis& zaxis() const
            {
                const auto& [x, y, z] = axes_;
                return z.settings();
            }
            /// Check whether spatial units occupy equal distances on screen.
            [[nodiscard]] bool equal_scale() const { return equal_; }
            /// Check whether automatic fitting is active, including during animation.
            [[nodiscard]] bool auto_fit() const { return fit_ || !times_.empty(); }
            /// Return the orientation used on first display and camera reset.
            [[nodiscard]] view initial_view() const noexcept { return initial_; }
            /// Check whether this figure has a Z coordinate.
            [[nodiscard]] bool spatial() const { return spatial_; }
            /// Borrow the resolved title after automatic labeling or explicit overrides.
            [[nodiscard]] const auto& title() const { return title_; }
            /// Borrow the coordinate buffers in drawing order, including scatter datasets.
            [[nodiscard]] const auto& lines() const { return lines_; }
            /// Borrow the labels anchored to this figure.
            [[nodiscard]] const auto& annotations() const & noexcept { return notes_; }
            /// Prevent a borrowed view from outliving its temporary owner.
            const auto& annotations() const && = delete;
            /// Inspect per-item rendering options in dataset order.
            [[nodiscard]] const auto& styles() const { return styles_; }
            /// Borrow the axis constraints and tick formatting for one coordinate.
            [[nodiscard]] const auto& options(std::size_t i) const { return options_.at(i); }
            /// Borrow the reference lines or planes in insertion order.
            [[nodiscard]] const auto& guides() const noexcept { return guides_; }
            /// Return the relative spatial box dimensions in XYZ order.
            [[nodiscard]] auto box_scale() const noexcept { return box_; }
            /// Borrow the layout and appearance of the legend.
            [[nodiscard]] const auto& legend_options() const noexcept { return legend_; }
            /// Return the optional grid override for this figure.
            [[nodiscard]] auto grid_visible() const noexcept { return grid_; }
            /// Return the figure-level legend override before session defaults.
            [[nodiscard]] auto legend_visible() const noexcept { return show_legend_; }
            /// Check whether increasing scalar values traverse the palette backwards.
            [[nodiscard]] bool reversed() const noexcept { return reverse_; }
            /// Check whether positive scalar values are mapped logarithmically.
            [[nodiscard]] bool log_colors() const noexcept { return log_colors_; }
            /// Return the palette currently selected for scalar data.
            [[nodiscard]] palette colormap() const { return palette_; }
            /// Return the tick formatting used by the shared color scale.
            [[nodiscard]] auto color_format() const noexcept { return color_format_; }
            /// Check whether the figure requests a visible scalar scale.
            [[nodiscard]] bool has_colorbar() const { return bar_; }

            /** One scale over all mapped samples, independent of the playhead. */
            [[nodiscard]] axis color_axis() const
            {
                detail::axis_state state{"Value"};
                std::optional<limits> extent;
                for (const auto& [kind, appearance, mapped] : styles_)
                {
                    if (!mapped) continue;
                    const auto& [field, bounds] = *mapped;
                    state.inherit(field);
                    if (!extent) extent = bounds;
                    const auto [lo, hi] = bounds;
                    auto& [lower, upper] = *extent;
                    lower = std::min(lo, lower);
                    upper = std::max(hi, upper);
                }
                if (extent)
                {
                    const auto [lo, hi] = color_limits_.value_or(*extent);
                    if (log_colors_) state.set_logarithmic();
                    const auto [lower, upper] = lo == hi ? detail::expand_constant(lo, log_colors_)
                                                         : limits{lo, hi};
                    state.set_limits(lower, upper);
                }
                return state.settings();
            }

            /// Inspect the optional tracked dataset and viewport radius.
            [[nodiscard]] const auto& focus() const { return focus_; }
            /// Borrow the named series defining the animation timeline.
            [[nodiscard]] const series& clock() const & noexcept { return times_; }
            /// Return the playback duration in wall seconds.
            [[nodiscard]] double duration() const { return seconds_; }
            /// Borrow the ordered timestamps associated with the plotted samples.
            [[nodiscard]] samples times() const & noexcept { return times_.values(); }
            /// Prevent a borrowed view from outliving its temporary owner.
            samples times() const && = delete;

            /** Interpolate the scientific timestamp, including between irregular samples. */
            [[nodiscard]] double time_at(double fraction) const
            {
                const auto t = times();
                if (t.empty() || !std::isfinite(fraction))
                    throw std::invalid_argument("Expected an animated figure and finite playhead");
                return std::lerp(t.front(), t.back(), std::clamp(fraction, 0., 1.));
            }

            /** Count samples at or before the playhead, including the initial state. */
            [[nodiscard]] std::size_t visible(double fraction) const
            {
                const auto t = times();
                const auto time = time_at(fraction);
                return static_cast<std::size_t>(std::ranges::upper_bound(t, time) - t.begin());
            }

        private:
            friend class detail::controls;
            friend class matrix;
            friend class playback;
            /// Borrow editable appearance fields from the session copy.
            auto display_settings()
            {
                return std::tie(grid_, show_legend_, legend_, box_, palette_, reverse_, styles_);
            }

            /// Borrow the coordinate scale and its interaction settings together.
            auto axis_settings(std::size_t i) { return std::tie(axes_[i], options_[i]); }

            /// Fill unspecified dataset colors in theme order, preserving explicit colors.
            void apply_cycle(const theme& preset)
            {
                const auto& cycle = preset.series_colors();
                std::size_t i = 0;
                for (auto& [kind, ink, mapped] : styles_)
                {
                    if (!ink.color()) ink.color(cycle[i % cycle.size()]);
                    ++i;
                }
            }
            /// Initialize a figure for the selected number of coordinates.
            explicit figure(bool spatial) : spatial_(spatial) {}
            using lines_type = std::vector<std::shared_ptr<const detail::curve>>;
            /// Locate a plotted item by its exact legend label.
            lines_type::const_iterator find(const std::string& label) const
            {
                return std::ranges::find(lines_, label, &detail::curve::label);
            }

            using axes_type = std::array<detail::axis_state, 3>;

            /// Require the scalar field to agree with the existing shared color scale.
            void check_color_unit(const series& field, std::size_t count) const
            {
                for (const auto& [kind, appearance, mapped] : std::span(styles_).first(count))
                {
                    if (!mapped) continue;
                    const auto& [other, bounds] = *mapped;
                    if (other.unit() != field.unit())
                        throw std::invalid_argument("Shared color scales require matching units");
                }
            }

            /// Validate the candidate and its inherited axes before publishing the new item.
            void append(std::shared_ptr<const detail::curve> data, detail::item_style settings,
                        const std::string& group_name = {})
            {
                const auto& [label, x, y, z] = *data;
                if (find(label) != lines_.end())
                    throw std::invalid_argument("Use a unique series label");
                if (!times_.empty() && times_.size() != x.size())
                    throw std::invalid_argument("Playback requires one timestamp per point");
                const auto& [kind, appearance, mapped] = settings;
                if (mapped)
                {
                    const auto& [field, bounds] = *mapped;
                    if (log_colors_) detail::axis_state::check_positive(field.values());
                    check_color_unit(field, styles_.size());
                }
                auto next = axes_;
                auto& [horizontal, vertical, depth] = next;
                horizontal.inherit(x);
                vertical.inherit(y, group_name);
                if (spatial_) depth.inherit(z);
                auto title = resolved_title(next);
                styles_.push_back(std::move(settings));
                try { lines_.push_back(std::move(data)); }
                catch (...) { styles_.pop_back(); throw; }
                last_begin_ = lines_.size() - 1;
                axes_ = std::move(next);
                title_ = std::move(title);
            }

            /// Derive a title from unambiguous axis quantities unless explicitly overridden.
            [[nodiscard]] std::string resolved_title(const axes_type& next) const
            {
                if (manual_title_) return title_;
                const auto& [horizontal, vertical, depth] = next;
                const auto& x = horizontal.quantity();
                const auto& y = vertical.quantity();
                const auto& z = depth.quantity();
                if (x.empty() || y.empty()) return {};
                if (!spatial_) return y + " vs " + x;
                if (z.empty()) return {};
                return x + ", " + y + ", " + z;
            }

            /// Validate existing samples, limits, ticks and annotations for a log transform.
            void check_log(std::size_t index) const
            {
                const auto& [label, range, scaling] = axes_[index].settings();
                if (scaling == scale::logarithmic) return;
                if (equal_ || focus_)
                    throw std::invalid_argument("Equal scaling and endpoint focus require linear axes");
                if (range)
                {
                    const auto& [lower, upper] = *range;
                    if (lower <= 0)
                        throw std::invalid_argument("Log axes require positive limits");
                }
                for (const auto& line : lines_)
                    detail::axis_state::check_positive(line->coordinates()[index]);
                for (const auto& note : notes_) note.check_positive(index);
                for (const auto& [dimension, value, text, ink, show] : guides_)
                    if (dimension == index && value <= 0)
                        throw std::invalid_argument("Log axes require positive reference values");
                const auto& [fit, invert, bounds, zoom, ticks, numbers] = options_[index];
                if (ticks) ticks->validate(true);
                if (bounds)
                {
                    const auto& [lo, hi] = *bounds;
                    detail::checked_range(lo, hi, true);
                }
            }

            /// Reject nonlinear axes for equal scaling and endpoint tracking.
            void require_linear() const
            {
                for (const auto& state : axes_)
                    if (!state.linear())
                        throw std::invalid_argument("Equal scaling and endpoint focus require linear axes");
            }

            /// Resolve the tracked dataset and check that its viewport remains finite.
            void set_focus(const std::string& label, double radius)
            {
                require_linear();
                const auto it = find(label);
                if (it == lines_.end() || !detail::positive(radius))
                    throw std::invalid_argument("Focus requires a known series and a positive radius");
                const auto [x, y, z] = (*it)->coordinates();
                const auto valid = [radius](double value) {
                    return std::isfinite(value - radius) && std::isfinite(value + radius)
                        && value - radius < value + radius;
                };
                if (!std::ranges::all_of(x, valid) || !std::ranges::all_of(y, valid) ||
                    !std::ranges::all_of(z, valid))
                    throw std::invalid_argument("Invalid focus bounds");
                focus_ = {static_cast<std::size_t>(it - lines_.begin()), radius};
            }

            /// Require strictly increasing epochs and one timestamp per point on every curve.
            void check_clock(samples times, double seconds) const
            {
                const bool valid = !lines_.empty() && times.size() >= 2 &&
                                   detail::positive(seconds);
                if (!valid)
                    throw std::invalid_argument("Playback needs lines, two samples and a positive duration");
                for (const auto& line : lines_)
                {
                    const auto& [label, x, y, z] = *line;
                    if (x.size() != times.size())
                        throw std::invalid_argument("Playback requires one timestamp per point");
                }
                if (!detail::increasing(times))
                    throw std::invalid_argument("Timestamps must be finite and strictly increasing");
            }

            axes_type axes_{detail::axis_state{"X"}, detail::axis_state{"Y"}, detail::axis_state{"Z"}};
            bool equal_{}, fit_{}, manual_title_{};
            bool spatial_;
            view initial_{};
            std::string title_;
            lines_type lines_;
            std::vector<detail::note> notes_;
            std::vector<detail::guide> guides_;
            std::array<detail::axis_options, 3> options_{};
            std::array<double, 3> box_{1,1,1};
            plots::legend legend_;
            std::optional<bool> grid_, show_legend_;
            bool reverse_{}, log_colors_{};
            std::vector<detail::item_style> styles_;
            std::size_t last_begin_{};
            palette palette_{viridis};
            std::optional<limits> color_limits_;
            bool bar_{};
            detail::tick_format color_format_{format::general, 4};
            std::optional<focus_target> focus_;
            series timeline_, times_;
            double seconds_{};
    };

    /** A builder retains its dimension through every configuration call. */
    template<int dimensions>
        requires (dimensions == 2 || dimensions == 3)
    class figure::builder final : public figure
    {
        public:
            /// Bind coordinate arity to the figure and validate any supplied view angles.
            builder() : figure(dimensions == 3) {}
            /// Bind coordinate arity to the figure and validate any supplied view angles.
            explicit builder(view initial) requires (dimensions == 3) : figure(true)
            {
                const auto& [elevation, azimuth] = initial;
                if (!std::isfinite(elevation) || !std::isfinite(azimuth))
                    throw std::invalid_argument("Expected finite view angles in degrees");
                initial_ = initial;
            }

            using figure::title;
            using figure::focus;
            using figure::colormap;

            /// Override the title inferred from the plotted quantities.
            builder& title(std::string text)
            {
                title_ = std::move(text);
                manual_title_ = true;
                return *this;
            }

            using figure::box_scale;
            /// Set positive relative lengths of the three displayed box edges.
            builder& box_scale(double x, double y, double z) requires (dimensions == 3)
            {
                if (!detail::positive(x) || !detail::positive(y) || !detail::positive(z))
                    throw std::invalid_argument("Expected positive finite box dimensions");
                box_ = {x, y, z};
                return *this;
            }

            /// Override grid visibility for this figure.
            builder& grid(bool show = true) { grid_ = show; return *this; }
            /// Configure visibility and layout of the figure legend.
            builder& legend(bool show = true) { show_legend_ = show; return *this; }
            /// Configure visibility and layout of the figure legend.
            builder& legend(plots::legend options)
            {
                legend_ = options;
                return legend(true);
            }

            /// Use symmetric logarithmic scaling on X for signed values.
            builder& symlogx() { return symmetric(0); }
            /// Reverse the X axis direction.
            builder& invertx(bool on = true) { return invert(0, on); }
            /// Override automatic fitting on X.
            builder& fitx(bool on = true) { return fit_axis(0, on); }
            /// Constrain the visible X coordinates to the supplied bounds.
            builder& xbounds(double lo, double hi) { return constrain(0, lo, hi, false); }
            /// Limit the visible X span while zooming.
            builder& xzoom(double lo, double hi) { return constrain(0, lo, hi, true); }
            /// Select X tick notation and precision.
            builder& xformat(format mode, int digits = 6) { return numbers(0, mode, digits); }
            /// Supply ordered X tick positions and optional labels.
            builder& xticks(std::vector<double> values, std::vector<std::string> labels = {}, bool keep = false)
            {
                return ticks(0, {std::move(values), std::move(labels), keep});
            }

            /// Use symmetric logarithmic scaling on Y for signed values.
            builder& symlogy() { return symmetric(1); }
            /// Reverse the Y axis direction.
            builder& inverty(bool on = true) { return invert(1, on); }
            /// Override automatic fitting on Y.
            builder& fity(bool on = true) { return fit_axis(1, on); }
            /// Constrain the visible Y coordinates to the supplied bounds.
            builder& ybounds(double lo, double hi) { return constrain(1, lo, hi, false); }
            /// Limit the visible Y span while zooming.
            builder& yzoom(double lo, double hi) { return constrain(1, lo, hi, true); }
            /// Select Y tick notation and precision.
            builder& yformat(format mode, int digits = 6) { return numbers(1, mode, digits); }
            /// Supply ordered Y tick positions and optional labels.
            builder& yticks(std::vector<double> values, std::vector<std::string> labels = {}, bool keep = false)
            {
                return ticks(1, {std::move(values), std::move(labels), keep});
            }

            /// Use symmetric logarithmic scaling on Z for signed values.
            builder& symlogz() requires (dimensions == 3) { return symmetric(2); }
            /// Reverse the Z axis direction.
            builder& invertz(bool on = true) requires (dimensions == 3) { return invert(2, on); }
            /// Override automatic fitting on Z.
            builder& fitz(bool on = true) requires (dimensions == 3) { return fit_axis(2, on); }
            /// Constrain the visible Z coordinates to the supplied bounds.
            builder& zbounds(double lo, double hi) requires (dimensions == 3) { return constrain(2, lo, hi, false); }
            /// Limit the visible Z span while zooming.
            builder& zzoom(double lo, double hi) requires (dimensions == 3) { return constrain(2, lo, hi, true); }
            /// Select Z tick notation and precision.
            builder& zformat(format mode, int digits = 6) requires (dimensions == 3) { return numbers(2, mode, digits); }
            /// Supply ordered Z tick positions and optional labels.
            builder& zticks(std::vector<double> values, std::vector<std::string> labels = {}, bool keep = false) requires (dimensions == 3)
            {
                return ticks(2, {std::move(values), std::move(labels), keep});
            }

            /// Mark a fixed X coordinate with a vertical reference line.
            builder& vline(plots::vline line) requires (dimensions == 2)
            {
                return guide(std::move(line).data());
            }
            /// Mark a fixed X coordinate with a vertical reference line.
            builder& vline(double value, std::string label = {}, plots::style ink = {}) requires (dimensions == 2)
            {
                return vline(plots::vline(value, std::move(label), ink));
            }
            /// Mark a fixed X coordinate with a vertical reference line.
            builder& vline(double value, plots::style ink) requires (dimensions == 2)
            {
                return vline(plots::vline(value, ink));
            }

            /// Mark a fixed Y coordinate with a horizontal reference line.
            builder& hline(plots::hline line) requires (dimensions == 2)
            {
                return guide(std::move(line).data());
            }
            /// Mark a fixed Y coordinate with a horizontal reference line.
            builder& hline(double value, std::string label = {}, plots::style ink = {}) requires (dimensions == 2)
            {
                return hline(plots::hline(value, std::move(label), ink));
            }
            /// Mark a fixed Y coordinate with a horizontal reference line.
            builder& hline(double value, plots::style ink) requires (dimensions == 2)
            {
                return hline(plots::hline(value, ink));
            }

            /// Mark the plane at a fixed X coordinate.
            builder& yzplane(double value, plots::style ink = {}) requires (dimensions == 3)
            {
                return guide({0, value, {}, ink});
            }
            /// Mark the plane at a fixed Y coordinate.
            builder& xzplane(double value, plots::style ink = {}) requires (dimensions == 3)
            {
                return guide({1, value, {}, ink});
            }
            /// Mark the plane at a fixed Z coordinate.
            builder& xyplane(double value, plots::style ink = {}) requires (dimensions == 3)
            {
                return guide({2, value, {}, ink});
            }

            /** Add a label independently of series, legends and axis fitting. */
            builder& annotate(annotation<dimensions> label)
            {
                for (int i = 0; i < dimensions; ++i)
                    if (axes_[i].logarithmic()) label.data().check_positive(i);
                notes_.push_back(std::move(label).data());
                return *this;
            }

            /// Attach a text label at the supplied data coordinates.
            builder& annotate(double x, double y, std::string text, text_style appearance = {})
                requires (dimensions == 2)
            {
                return annotate(annotation(x, y, std::move(text), appearance));
            }

            /// Attach a text label at the supplied data coordinates.
            builder& annotate(double x, double y, double z, std::string text, text_style appearance = {})
                requires (dimensions == 3)
            {
                return annotate(annotation(x, y, z, std::move(text), appearance));
            }

            /** Explicit labels override inherited names and units in either call order. */
            builder& xlabel(std::string text) { return label(0, std::move(text)); }
            /// Override the inferred Y axis label.
            builder& ylabel(std::string text) { return label(1, std::move(text)); }
            /// Override the inferred Z axis label.
            builder& zlabel(std::string text) requires (dimensions == 3)
            {
                return label(2, std::move(text));
            }

            /// Set fixed lower and upper X limits in data units.
            builder& xlim(double lo, double hi) { return range(0, lo, hi); }
            /// Set fixed lower and upper Y limits in data units.
            builder& ylim(double lo, double hi) { return range(1, lo, hi); }
            /// Set fixed lower and upper Z limits in data units.
            builder& zlim(double lo, double hi) requires (dimensions == 3) { return range(2, lo, hi); }

            /// Require positive samples and select logarithmic scaling on X.
            builder& logx() { return log_axis(0); }
            /// Require positive samples and select logarithmic scaling on Y.
            builder& logy() { return log_axis(1); }
            /// Require positive samples and select logarithmic scaling on Z.
            builder& logz() requires (dimensions == 3) { return log_axis(2); }
            /// Validate both coordinates before enabling logarithmic X and Y scales.
            builder& loglog() requires (dimensions == 2)
            {
                check_log(0);
                check_log(1);
                auto& [x, y, z] = axes_;
                x.set_logarithmic();
                y.set_logarithmic();
                return *this;
            }

            /** Preserve spatial proportions in the backend. */
            builder& equal()
            {
                require_linear();
                equal_ = true;
                return *this;
            }

            /** Fit visible samples on axes without explicit limits. */
            builder& fit()
            {
                fit_ = true;
                return *this;
            }

            /** Reuse a configured line without copying its samples. */
            builder& line(const plots::line<dimensions>& item)
            {
                append(item.data(), item.settings());
                return *this;
            }

            /// Copy raw coordinates into a named line dataset.
            builder& line(std::string label, samples x, samples y, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return line(plots::line(std::move(label), x, y, appearance));
            }

            /// Inherit coordinate labels, units and styling from the supplied series.
            builder& line(series x, series y, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return line(plots::line(std::move(x), std::move(y), appearance));
            }

            /// Copy raw coordinates into a named line dataset.
            builder& line(std::string label, samples x, samples y, samples z, plots::style appearance = {})
                requires (dimensions == 3)
            {
                return line(plots::line(std::move(label), x, y, z, appearance));
            }

            /// Inherit coordinate labels, units and styling from the supplied series.
            builder& line(series x, series y, series z, plots::style appearance = {})
                requires (dimensions == 3)
            {
                return line(plots::line(std::move(x), std::move(y), std::move(z), appearance));
            }

            /// Append independently sampled line datasets as one styling group.
            builder& line(const group& items, plots::style appearance = {})
            {
                return independent<plots::line<dimensions>>(items, appearance);
            }

            /// Append shared-coordinate line datasets as one styling group.
            builder& line(const series& x, const group& ys, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return shared_axis<plots::line<2>>(x, ys, appearance);
            }

            /** Reuse a configured scatter without copying its samples. */
            builder& scatter(const plots::scatter<dimensions>& item)
            {
                append(item.data(), item.settings());
                return *this;
            }

            /// Copy raw coordinates into a named scatter dataset.
            builder& scatter(std::string label, samples x, samples y, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return scatter(plots::scatter(std::move(label), x, y, appearance));
            }

            /// Inherit coordinate labels, units and styling from the supplied series.
            builder& scatter(series x, series y, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return scatter(plots::scatter(std::move(x), std::move(y), appearance));
            }

            /// Copy raw coordinates into a named scatter dataset.
            builder& scatter(std::string label, samples x, samples y, samples z, plots::style appearance = {})
                requires (dimensions == 3)
            {
                return scatter(plots::scatter(std::move(label), x, y, z, appearance));
            }

            /// Inherit coordinate labels, units and styling from the supplied series.
            builder& scatter(series x, series y, series z, plots::style appearance = {})
                requires (dimensions == 3)
            {
                return scatter(plots::scatter(std::move(x), std::move(y), std::move(z), appearance));
            }

            /// Append independently sampled scatter datasets as one styling group.
            builder& scatter(const group& items, plots::style appearance = {})
            {
                return independent<plots::scatter<dimensions>>(items, appearance);
            }

            /// Append shared-coordinate scatter datasets as one styling group.
            builder& scatter(const series& x, const group& ys, plots::style appearance = {})
                requires (dimensions == 2)
            {
                return shared_axis<plots::scatter<2>>(x, ys, appearance);
            }

            /** Override the most recently added item or group in this figure only. */
            builder& style(const plots::style& overrides)
            {
                for (auto& settings : last()) settings.apply(overrides);
                return *this;
            }

            /// Set a uniform color on the most recently added dataset or group.
            builder& color(rgb value) { return style(plots::style{}.color(value)); }

            /** Apply point channels to the last item or group, after checking every member. */
            builder& points(point_style values)
            {
                return point_options([&](auto& ink, std::size_t n) { ink.points(values, n); });
            }

            /** One extra quantity per point for the nearest-sample overlay. */
            builder& tooltip(const series& field)
            {
                return point_options([&](auto& ink, std::size_t n) { ink.tooltip(field, n); });
            }

            /// Map a scalar field to marker radii in pixels.
            builder& size_by(const series& field, float small = 2, float large = 8)
            {
                return point_options([&](auto& ink, std::size_t n) { ink.size_by(field, n, small, large); });
            }

            /// Map a scalar field through the shared palette for the last item or group.
            builder& color_by(series field)
            {
                auto items = last();
                for (const auto& item : std::span(lines_).subspan(last_begin_))
                {
                    const auto& [label, x, y, z] = *item;
                    if (field.size() != x.size())
                        throw std::invalid_argument("Expected one color sample per point");
                }
                if (log_colors_) detail::axis_state::check_positive(field.values());
                check_color_unit(field, last_begin_);
                const auto mapping = detail::mapping::make(std::move(field));
                for (auto& [kind, appearance, mapped] : items)
                    mapped = mapping;
                return *this;
            }

            /// Select the marker shape and optional radius for the last dataset or group.
            builder& marker(plots::marker value)
            {
                return style(plots::style{}.marker(value));
            }

            /// Select the marker shape and optional radius for the last dataset or group.
            builder& marker(plots::marker value, float size)
            {
                return style(plots::style{}.marker(value, size));
            }

            /// Choose the shared scalar palette and its direction.
            builder& colormap(palette value, bool reverse = false)
            {
                palette_ = value;
                reverse_ = reverse;
                return *this;
            }

            /// Map positive scalar values through a logarithmic color scale.
            builder& logcolor()
            {
                if (color_limits_)
                {
                    const auto& [lo, hi] = *color_limits_;
                    detail::checked_range(lo, hi, true);
                }
                for (const auto& [kind, appearance, mapped] : styles_)
                    if (mapped)
                    {
                        const auto& [field, range] = *mapped;
                        detail::axis_state::check_positive(field.values());
                    }
                log_colors_ = true;
                return *this;
            }
            /// Configure the visible scalar scale and its numeric formatting.
            builder& colorbar(format mode = format::general, int digits = 4)
            {
                const detail::tick_format next{mode, digits};
                next.validate();
                color_format_ = next;
                bar_ = true;
                return *this;
            }

            /// Fix the shared color range in scalar data units.
            builder& clim(double lo, double hi)
            {
                color_limits_ = detail::checked_range(lo, hi, log_colors_);
                return *this;
            }

            /// Retain recorded epochs without starting playback.
            builder& timeline(series epochs)
            {
                timeline_ = std::move(epochs);
                return *this;
            }

            /// Play recorded epochs, leaving a single snapshot static.
            builder& animate()
            {
                if (timeline_.size() == 1) return *this;
                if (timeline_.empty()) throw std::invalid_argument("Supply timestamps for this figure");
                return animate(timeline_);
            }

            /** Play the supplied timestamps over a duration in wall seconds. */
            builder& animate(samples times, double seconds = 10)
            {
                check_clock(times, seconds);
                return set_clock(series("", times), seconds);
            }

            /** Reuse the same timestamps for plotted coordinates and playback. */
            builder& animate(std::same_as<series> auto times, double seconds = 10)
            {
                check_clock(times.values(), seconds);
                return set_clock(std::move(times), seconds);
            }

            /** Follow an endpoint without changing the plotted coordinates. */
            builder& focus(const std::string& label, double radius)
            {
                set_focus(label, radius);
                return *this;
            }

        private:
            /// Validate all point overrides on copies before replacing the original styles.
            builder& point_options(auto update)
            {
                auto items = last();
                std::vector<detail::item_style> next(items.begin(), items.end());
                for (std::size_t i = 0; i < next.size(); ++i)
                {
                    auto& [kind, ink, mapped] = next[i];
                    const auto& [name, x, y, z] = *lines_[last_begin_ + i];
                    update(ink, x.size());
                }
                std::ranges::move(next, items.begin());
                return *this;
            }

            /// Add a reference after checking its coordinate against the selected scale.
            builder& guide(detail::guide line)
            {
                const auto& [i, value, text, ink, show] = line;
                if (!std::isfinite(value) || (axes_[i].logarithmic() && value <= 0))
                    throw std::invalid_argument("Invalid reference coordinate");
                guides_.push_back(std::move(line));
                return *this;
            }

            /// Enable a signed logarithmic axis after checking layout constraints.
            builder& symmetric(std::size_t i)
            {
                if (equal_ || focus_) throw std::invalid_argument("Equal scaling and focus require linear axes");
                axes_[i].set_symlog();
                return *this;
            }

            /// Override automatic fitting for one coordinate.
            builder& fit_axis(std::size_t i, bool on)
            {
                auto& [fit, inverted, bounds, zoom, ticks, numbers] = options_[i];
                fit = on;
                return *this;
            }

            /// Reverse the selected coordinate's display direction.
            builder& invert(std::size_t i, bool on)
            {
                auto& [fit, inverted, bounds, zoom, ticks, numbers] = options_[i];
                inverted = on;
                return *this;
            }

            /// Apply ordered limits to the visible domain or the permitted zoom span.
            builder& constrain(std::size_t i, double lo, double hi, bool span)
            {
                auto& [fit, inverted, bounds, zoom, ticks, numbers] = options_[i];
                (span ? zoom : bounds) = detail::checked_range(lo, hi, span || axes_[i].logarithmic());
                return *this;
            }

            /// Store validated tick notation and precision for one coordinate.
            builder& numbers(std::size_t i, format mode, int digits)
            {
                const detail::tick_format next{mode, digits};
                next.validate();
                auto& [fit, inverted, bounds, zoom, ticks, numbers] = options_[i];
                numbers = next;
                return *this;
            }

            /// Own tick positions and labels so their renderer pointers remain stable.
            builder& ticks(std::size_t i, detail::tick_set next)
            {
                next.validate(axes_[i].logarithmic());
                auto& [fit, inverted, bounds, zoom, ticks, numbers] = options_[i];
                auto data = std::make_shared<detail::tick_set>(std::move(next));
                data->index_labels();
                ticks = std::move(data);
                return *this;
            }

            /// Borrow the most recently added item or group for style updates.
            std::span<detail::item_style> last()
            {
                if (styles_.empty())
                    throw std::invalid_argument("Add a line or scatter before styling it");
                return std::span(styles_).subspan(last_begin_);
            }

            /// Prefer an unambiguous recorded name and fall back to a stable particle identifier.
            builder& label(std::size_t index, std::string text)
            {
                axes_[index].set_label(std::move(text));
                return *this;
            }

            /// Set explicit limits in the current coordinate domain.
            builder& range(std::size_t index, double lo, double hi)
            {
                axes_[index].set_limits(lo, hi);
                return *this;
            }

            /// Validate existing data before enabling the selected log transform.
            builder& log_axis(std::size_t index)
            {
                check_log(index);
                axes_[index].set_logarithmic();
                return *this;
            }

            /** Stage the whole group so a rejected member leaves the figure unchanged. */
            template<class Members, class MakeItem>
            builder& append_group(const Members& members, MakeItem make_item,
                                  const std::string& axis_name, const plots::style& overrides)
            {
                auto next = *this;
                for (const auto& member : members)
                {
                    const auto& item = make_item(member);
                    auto settings = item.settings();
                    settings.apply(overrides);
                    next.append(item.data(), std::move(settings), axis_name);
                }
                const auto first = lines_.size();
                *this = std::move(next);
                last_begin_ = first;
                return *this;
            }

            /// Pair each group member with the same independent coordinate buffer.
            template<class Item>
            builder& shared_axis(const series& x, const group& ys, const plots::style& appearance)
            {
                const auto pair = [&x](const series& y) { return Item(x, y); };
                return append_group(ys.members(), pair, ys.name(), appearance);
            }

            /// Append a group whose members each supply their own coordinates.
            template<class Item>
            builder& independent(const group& items, const plots::style& appearance)
            {
                return append_group(items.datasets<Item>(), std::identity{}, {}, appearance);
            }

            /// Retain validated timestamps and the playback duration.
            builder& set_clock(series times, double seconds)
            {
                times_ = std::move(times);
                seconds_ = seconds;
                return *this;
            }
    };

    /// Start a planar figure with independent X and Y coordinates.
    inline figure::builder<2> figure::xy() { return {}; }
    /// Start a spatial figure with the requested initial view angles in degrees.
    inline figure::builder<3> figure::xyz(view initial) { return builder<3>(initial); }

    /** A matrix owns figures in reading order. Pane geometry stays internal. */
    class matrix
    {
        public:
            /** Fit a flat list into a near-square grid. Three figures use a large leading pane. */
            explicit matrix(std::vector<figure> figures)
                : figures_(std::move(figures)), automatic_(true)
            {
                check_figures();
                balance();
            }

            /** Each supplied row divides its width evenly among its figures. */
            matrix(std::initializer_list<std::initializer_list<figure>> rows)
            {
                offsets_.push_back(0);
                for (const auto& row : rows)
                {
                    if (!row.size()) throw std::invalid_argument("Matrix rows cannot be empty");
                    figures_.insert(figures_.end(), row.begin(), row.end());
                    offsets_.push_back(figures_.size());
                    columns_ = std::max(columns_, row.size());
                }
                rows_ = rows.size();
                check_figures();
            }

            /** A fixed grid can be filled incrementally in row-major order. */
            matrix(std::size_t rows, std::size_t columns, std::vector<figure> figures = {})
                : figures_(std::move(figures)), rows_(rows), columns_(columns)
            {
                if (!rows || !columns || rows > max_count / columns || size() > capacity())
                    throw std::invalid_argument("Invalid matrix dimensions or too many figures");
                for (const auto& fig : figures_) check_figure(fig);
            }

            /// Append a pane in reading order after validating capacity and shared axes.
            matrix& add(figure fig)
            {
                if (size() == max_count || (!automatic_ && offsets_.empty() && size() == capacity()))
                    throw std::length_error("The matrix is full");
                check_figure(fig);
                for (std::size_t i = 0; i < links_.size(); ++i)
                    if (links_[i]) validate_link(i, &fig);
                figures_.push_back(std::move(fig));
                if (automatic_) balance();
                if (!offsets_.empty())
                {
                    offsets_.back() = size();
                    columns_ = std::max(columns_, size() - offsets_[rows_ - 1]);
                }
                return *this;
            }

            /// Synchronize recorded panes only when their physical epochs and units agree.
            matrix& animate()
            {
                if (figures_.empty()) throw std::invalid_argument("No panes to animate");
                const auto& clock = figures_.front().timeline_;
                if (clock.empty()) throw std::invalid_argument("Supply timestamps for this matrix");
                for (const auto& fig : figures_)
                {
                    const auto& other = fig.timeline_;
                    if (clock.unit() != other.unit() || !std::ranges::equal(clock.values(), other.values()))
                        throw std::invalid_argument("Matrix panes have different recording clocks");
                }
                if (clock.size() == 1) return *this;
                return animate(clock);
            }

            /// Validate every pane before installing one immutable playback clock.
            matrix& animate(std::same_as<series> auto clock, double seconds = 10)
            {
                if (figures_.empty()) throw std::invalid_argument("No panes to animate");
                for (const auto& fig : figures_) fig.check_clock(clock.values(), seconds);
                for (auto& fig : figures_)
                {
                    fig.times_ = clock;
                    fig.seconds_ = seconds;
                }
                return *this;
            }

            /// Supply a numerical clock in the same coordinate order as the pane samples.
            matrix& animate(samples times, double seconds = 10)
            {
                return animate(series("", times), seconds);
            }

            /// Return the number of layout rows.
            [[nodiscard]] std::size_t rows() const noexcept { return rows_; }
            /// Return the maximum number of columns across rows.
            [[nodiscard]] std::size_t columns() const noexcept { return columns_; }
            /// Return the number of occupied panes.
            [[nodiscard]] std::size_t size() const noexcept { return figures_.size(); }
            /// Return the number of available layout positions including filled cells.
            [[nodiscard]] std::size_t capacity() const noexcept
            {
                return offsets_.empty() && !featured() ? rows_ * columns_ : size();
            }
            /// Borrow figures in insertion order for inspection.
            [[nodiscard]] const auto& figures() const & noexcept { return figures_; }
            /// Prevent a borrowed view from outliving its temporary owner.
            const std::vector<figure>& figures() const && = delete;

            /** Zero-based lookup. Both left cells belong to the first pane in the three-figure layout. */
            [[nodiscard]] const figure& at(std::size_t row, std::size_t column) const &
            {
                if (row >= rows_ || column >= columns_)
                    throw std::out_of_range("Cell outside matrix");
                if (featured()) return figures_[column ? row + 1 : 0];
                if (offsets_.empty()) return figures_.at(row * columns_ + column);
                if (column >= offsets_[row + 1] - offsets_[row])
                    throw std::out_of_range("Cell outside matrix row");
                return figures_[offsets_[row] + column];
            }
            /// Prevent a borrowed view from outliving its temporary owner.
            const figure& at(std::size_t, std::size_t) const && = delete;

            /// Check whether planar panes share their horizontal range.
            [[nodiscard]] bool shares_x() const noexcept
            {
                const auto& [x, y] = links_;
                return x;
            }
            /// Check whether planar panes share their vertical range.
            [[nodiscard]] bool shares_y() const noexcept
            {
                const auto& [x, y] = links_;
                return y;
            }
            /// Check whether matching labels are toggled together across panes.
            [[nodiscard]] bool shared_legend() const noexcept { return legend_; }
            /// Return the optional gap between adjacent panes in pixels.
            [[nodiscard]] auto spacing() const noexcept { return spacing_; }

            /// Link horizontal navigation across compatible planar panes.
            matrix& sharex() { return link(0); }
            /// Link vertical navigation across compatible planar panes.
            matrix& sharey() { return link(1); }
            /// Borrow the layout and appearance of the legend.
            [[nodiscard]] const auto& legend_options() const noexcept { return legend_options_; }
            /// Share a single interactive legend across matching pane labels.
            matrix& legend(plots::legend options) noexcept { legend_options_ = options; return legend(); }
            /// Share a single interactive legend across matching pane labels.
            matrix& legend() noexcept { legend_ = true; return *this; }
            /// Set the gap between panes in pixels.
            matrix& spacing(float pixels)
            {
                if (!detail::nonnegative(pixels))
                    throw std::invalid_argument("Expected a finite nonnegative pane spacing");
                spacing_ = pixels;
                return *this;
            }

        private:
            friend class playback;
            /// Edit shared legend options on the session copy.
            auto& shared_options() noexcept { return legend_options_; }
            /// Borrow mutable panes for session-local interaction.
            auto& panes() noexcept { return figures_; }
            static constexpr std::size_t max_count = std::numeric_limits<int>::max();
            std::vector<figure> figures_;
            std::vector<std::size_t> offsets_;
            std::size_t rows_{}, columns_{};
            bool automatic_{}, legend_{};
            std::optional<float> spacing_;
            plots::legend legend_options_;
            std::array<bool, 2> links_{};

            /// Reject panes with no drawable datasets.
            static void check_figure(const figure& fig)
            {
                if (fig.lines().empty()) throw std::invalid_argument("Add a series to each figure");
            }

            /// Validate the matrix size and each supplied figure.
            void check_figures() const
            {
                if (figures_.empty() || size() > max_count)
                    throw std::invalid_argument("Expected a nonempty matrix of figures");
                for (const auto& fig : figures_) check_figure(fig);
            }

            /// Choose a compact row and column count for automatic placement.
            void balance()
            {
                columns_ = static_cast<std::size_t>(std::ceil(std::sqrt(double(size()))));
                rows_ = 1 + (size() - 1) / columns_;
            }

            /// Check for the automatic three-figure layout with one tall left pane.
            [[nodiscard]] bool featured() const noexcept { return automatic_ && size() == 3; }

            /** A pane occupies a fraction of the matrix before spacing is deducted. */
            struct pane { float left, top, width, height; };

            /// Resolve the pane rectangle as fractions of the available matrix area.
            [[nodiscard]] pane placement(std::size_t index) const
            {
                if (featured())
                {
                    if (!index) return {0, 0, 2.f/3, 1};
                    return {2.f/3, index == 1 ? 0.f : .5f, 1.f/3, .5f};
                }
                auto row = index / columns_, column = index % columns_, count = columns_;
                if (!offsets_.empty())
                {
                    row = std::ranges::upper_bound(offsets_, index) - offsets_.begin() - 1;
                    column = index - offsets_[row];
                    count = offsets_[row + 1] - offsets_[row];
                }
                return {float(column)/count, float(row)/rows_, 1.f/count, 1.f/rows_};
            }

            /// Validate all existing panes before sharing a coordinate range.
            matrix& link(std::size_t dimension)
            {
                validate_link(dimension);
                links_[dimension] = true;
                return *this;
            }

            /** Only like-scaled 2D axes with compatible units can share navigation. */
            void validate_link(std::size_t dimension, const figure* extra = nullptr) const
            {
                std::optional<scale> mode;
                std::optional<limits> fixed;
                std::string_view unit;
                const auto check = [&](const figure& fig) {
                    if (fig.spatial()) return;
                    if (fig.focus() || fig.equal_scale())
                        throw std::invalid_argument("Linked axes conflict with focus or equal aspect");
                    const auto& [label, range, scaling] = dimension ? fig.yaxis() : fig.xaxis();
                    if (mode && *mode != scaling)
                        throw std::invalid_argument("Shared axes require matching scales");
                    mode = scaling;
                    if (range && fixed)
                    {
                        const auto [lo, hi] = *fixed;
                        const auto [a, b] = *range;
                        if (a != lo || b != hi)
                            throw std::invalid_argument("Shared axes have conflicting limits");
                    }
                    if (range) fixed = range;
                    for (const auto& item : fig.lines())
                    {
                        const auto& [name, x, y, z] = *item;
                        const auto& candidate = (dimension ? y : x).unit();
                        if (candidate.empty()) continue;
                        if (!unit.empty() && unit != candidate)
                            throw std::invalid_argument("Shared axes require matching units");
                        unit = candidate;
                    }
                };
                for (const auto& fig : figures_) check(fig);
                if (extra) check(*extra);
            }
    };
}
