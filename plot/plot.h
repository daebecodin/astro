#pragma once

#include "axis.h"
#include "data/curve.h"
#include "data/group.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace plots
{
    struct focus_target
    {
        std::size_t index;
        double radius;
    };

    /** A completed figure owns its series. Panes can store either dimension by value. */
    class figure
    {
        public:
            template<int dimensions>
                requires (dimensions == 2 || dimensions == 3)
            class builder;

            [[nodiscard]] static builder<2> d2();
            [[nodiscard]] static builder<3> d3();

            [[nodiscard]] const axis& xaxis() const { return axes_[0].settings(); }
            [[nodiscard]] const axis& yaxis() const { return axes_[1].settings(); }
            [[nodiscard]] const axis& zaxis() const { return axes_[2].settings(); }
            [[nodiscard]] bool equal_scale() const { return equal_; }
            [[nodiscard]] bool auto_fit() const { return fit_ || !times_.empty(); }
            [[nodiscard]] bool spatial() const { return spatial_; }
            [[nodiscard]] const auto& title() const { return title_; }
            [[nodiscard]] const auto& lines() const { return lines_; }
            [[nodiscard]] const auto& focus() const { return focus_; }
            [[nodiscard]] double duration() const { return seconds_; }
            [[nodiscard]] samples times() const & noexcept { return times_.values(); }
            samples times() const && = delete;

            /** Count samples at or before the playhead, including the initial state. */
            [[nodiscard]] std::size_t visible(double fraction) const
            {
                const auto t = times();
                if (t.empty() || !std::isfinite(fraction))
                    throw std::invalid_argument("Expected an animated figure and finite playhead");
                const auto time = std::lerp(t.front(), t.back(), std::clamp(fraction, 0., 1.));
                return static_cast<std::size_t>(std::ranges::upper_bound(t, time) - t.begin());
            }

        private:
            explicit figure(bool spatial) : spatial_(spatial) {}
            using lines_type = std::vector<std::shared_ptr<const detail::curve>>;
            lines_type::const_iterator find(const std::string& label) const
            {
                return std::ranges::find(lines_, label, &detail::curve::label);
            }

            void check_line(const std::string& label, samples x, samples y, samples z) const
            {
                const bool valid = !x.empty() && x.size() == y.size() &&
                    (spatial_ ? z.size() == x.size() : z.empty());
                if (!valid || !std::in_range<int>(x.size()))
                    throw std::invalid_argument("Expected matching, nonempty coordinate arrays");
                const bool invalid_label = label.empty() || label.contains("##") ||
                                           label.contains('\0') || find(label) != lines_.end();
                if (invalid_label)
                    throw std::invalid_argument("Use a unique series label without ## or nulls");
                if (!times_.empty() && times_.size() != x.size())
                    throw std::invalid_argument("Playback requires one timestamp per point");
            }

            using axes_type = std::array<detail::axis_state, 3>;

            void append(detail::curve line, const std::string& group_name = {})
            {
                auto next = axes_;
                auto& [horizontal, vertical, depth] = next;
                const auto& [label, x, y, z] = line;
                horizontal.inherit(x);
                vertical.inherit(y, group_name);
                if (spatial_) depth.inherit(z);
                auto title = resolved_title(next);
                lines_.push_back(std::make_shared<const detail::curve>(std::move(line)));
                axes_ = std::move(next);
                title_ = std::move(title);
            }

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
            }

            void require_linear() const
            {
                for (const auto& state : axes_)
                    if (state.logarithmic())
                        throw std::invalid_argument("Equal scaling and endpoint focus require linear axes");
            }

            void set_focus(const std::string& label, double radius)
            {
                require_linear();
                const auto it = find(label);
                if (it == lines_.end() || !std::isfinite(radius) || radius <= 0)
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

            void check_clock(samples times, double seconds) const
            {
                const bool valid = !lines_.empty() && times.size() >= 2 &&
                                   std::isfinite(seconds) && seconds > 0;
                if (!valid)
                    throw std::invalid_argument("Playback needs lines, two samples and a positive duration");
                for (const auto& line : lines_)
                {
                    const auto& [label, x, y, z] = *line;
                    if (x.size() != times.size())
                        throw std::invalid_argument("Playback requires one timestamp per point");
                }
                for (std::size_t i = 0; i < times.size(); ++i)
                    if (!std::isfinite(times[i]) || (i && times[i] <= times[i - 1]))
                        throw std::invalid_argument("Timestamps must be finite and strictly increasing");
            }

            axes_type axes_{detail::axis_state{"X"}, detail::axis_state{"Y"}, detail::axis_state{"Z"}};
            bool equal_{}, fit_{}, manual_title_{};
            bool spatial_;
            std::string title_;
            lines_type lines_;
            std::optional<focus_target> focus_;
            series times_;
            double seconds_{};
    };

    /** A builder retains its dimension through every configuration call. */
    template<int dimensions>
        requires (dimensions == 2 || dimensions == 3)
    class figure::builder final : public figure
    {
        public:
            builder() : figure(dimensions == 3) {}
            using figure::title;
            using figure::focus;

            builder& title(std::string text)
            {
                title_ = std::move(text);
                manual_title_ = true;
                return *this;
            }

            /** Explicit labels override inherited names and units in either call order. */
            builder& xlabel(std::string text) { return label(0, std::move(text)); }
            builder& ylabel(std::string text) { return label(1, std::move(text)); }
            builder& zlabel(std::string text) requires (dimensions == 3)
            {
                return label(2, std::move(text));
            }

            builder& xlim(double lo, double hi) { return range(0, lo, hi); }
            builder& ylim(double lo, double hi) { return range(1, lo, hi); }
            builder& zlim(double lo, double hi) requires (dimensions == 3) { return range(2, lo, hi); }

            builder& logx() { return log_axis(0); }
            builder& logy() { return log_axis(1); }
            builder& logz() requires (dimensions == 3) { return log_axis(2); }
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

            /** Copy raw samples only after checking the sizes and legend label. */
            builder& line(std::string label, samples x, samples y) requires (dimensions == 2)
            {
                return raw_line(std::move(label), x, y, {});
            }

            builder& line(std::string label, samples x, samples y, samples z) requires (dimensions == 3)
            {
                return raw_line(std::move(label), x, y, z);
            }

            /** Reuse the supplied buffers and inherit the final coordinate's name. */
            builder& line(series x, series y) requires (dimensions == 2)
            {
                return named_line(std::move(x), std::move(y), {});
            }

            builder& line(series x, series y, series z) requires (dimensions == 3)
            {
                return named_line(std::move(x), std::move(y), std::move(z));
            }

            /** Overlay all members on one shared x axis. Commit only a complete group. */
            builder& line(const series& x, const group& ys) requires (dimensions == 2)
            {
                auto next = *this;
                for (const auto& y : ys.members())
                    next.named_line(x, y, {}, ys.name());
                *this = std::move(next);
                return *this;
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
            builder& label(std::size_t index, std::string text)
            {
                axes_[index].set_label(std::move(text));
                return *this;
            }

            builder& range(std::size_t index, double lo, double hi)
            {
                axes_[index].set_limits(lo, hi);
                return *this;
            }

            builder& log_axis(std::size_t index)
            {
                check_log(index);
                axes_[index].set_logarithmic();
                return *this;
            }

            builder& raw_line(std::string label, samples x, samples y, samples z)
            {
                check_line(label, x, y, z);
                append({std::move(label), {"", x}, {"", y}, {"", z}});
                return *this;
            }

            builder& named_line(series x, series y, series z, const std::string& group_name = {})
            {
                const auto& label = dimensions == 3 ? z.name() : y.name();
                check_line(label, x.values(), y.values(), z.values());
                append({label, std::move(x), std::move(y), std::move(z)}, group_name);
                return *this;
            }

            builder& set_clock(series times, double seconds)
            {
                times_ = std::move(times);
                seconds_ = seconds;
                return *this;
            }
    };

    inline figure::builder<2> figure::d2() { return {}; }
    inline figure::builder<3> figure::d3() { return {}; }

    /** One figure per cell, filled left to right and then top to bottom. */
    class pane
    {
        public:
            static pane grid(std::size_t rows, std::size_t columns, std::vector<figure> figures)
            {
                if (!columns || figures.empty() || figures.size() % columns ||
                    figures.size() / columns != rows || !std::in_range<int>(figures.size()))
                    throw std::invalid_argument("Supply one figure per grid cell");
                for (const auto& fig : figures)
                    if (fig.lines().empty())
                        throw std::invalid_argument("Add a series to each figure");
                return pane(columns, std::move(figures));
            }

            [[nodiscard]] std::size_t columns() const { return columns_; }
            [[nodiscard]] std::size_t rows() const { return figures_.size() / columns_; }
            [[nodiscard]] const auto& figures() const { return figures_; }

        private:
            pane(std::size_t columns, std::vector<figure> figures)
                : columns_(columns), figures_(std::move(figures)) {}
            std::size_t columns_;
            std::vector<figure> figures_;
    };
}
