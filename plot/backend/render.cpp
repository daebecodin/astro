/** @file
 * Prepare plot resources, apply interaction and draw each pane of a playback session.
 */
#include "render.h"
#include "theme.h"
#include "drawing.h"

#include <imgui.h>
#include <implot.h>
#include <implot3d.h>

#include <unordered_map>
#include <cstdio>

namespace plots
{
    namespace
    {
        /// Center visible axes on the current endpoint of the tracked dataset.
        void focus_limits(const figure& fig, std::size_t count)
        {
            if (!fig.focus()) return;
            const auto& [index, r] = *fig.focus();
            const auto [x, y, z] = fig.lines()[index]->coordinates();
            const auto i = count ? count - 1 : x.size() - 1;
            if (fig.spatial())
                ImPlot3D::SetupAxesLimits(x[i]-r, x[i]+r, y[i]-r, y[i]+r, z[i]-r, z[i]+r,
                                          ImPlot3DCond_Always);
            else
                ImPlot::SetupAxesLimits(x[i]-r, x[i]+r, y[i]-r, y[i]+r, ImPlotCond_Always);
        }

        /// Show endpoint coordinates and the corresponding recorded time near the cursor.
        void hover(const std::string& label, const std::array<samples, 3>& coordinates, int i, samples times)
        {
            const auto& [x, y, z] = coordinates;
            const auto [px, py] = z.empty() ? ImPlot::PlotToPixels(x[i], y[i])
                                            : ImPlot3D::PlotToPixels(x[i], y[i], z[i]);
            if (!ImGui::IsMouseHoveringRect({px-7, py-7}, {px+7, py+7})) return;
            ImGui::BeginTooltip();
            ImGui::TextUnformatted(label.c_str());
            if (!times.empty()) ImGui::Text("t = %.8g", times[i]);
            ImGui::Text("x = %.8g   y = %.8g", x[i], y[i]);
            if (!z.empty()) ImGui::Text("z = %.8g", z[i]);
            ImGui::EndTooltip();
        }

        /** Start linked views at the union of their data. Explicit limits stay locked. */
        std::optional<detail::axis_link> initial_link(const matrix& layout, std::size_t dimension)
        {
            constexpr double infinity = std::numeric_limits<double>::infinity();
            limits bounds{infinity, -infinity};
            bool log = false;
            for (const auto& fig : layout.figures())
            {
                if (fig.spatial()) continue;
                const auto& [label, range, scaling] = dimension ? fig.yaxis() : fig.xaxis();
                if (range) return detail::axis_link{*range, true};
                log = scaling == scale::logarithmic;
                detail::extend_bounds(bounds, fig, dimension);
            }
            const auto [lo, hi] = bounds;
            if (lo > hi) return std::nullopt;
            if (lo == hi) return detail::axis_link{detail::expand_constant(lo, log), false};
            return detail::axis_link{{lo, hi}, false};
        }

        // BeginPlot has registered the pane as the current ImGui item. Handle input
        // before axis setup so the first wheel event can zoom an auto-fitting plot.
        /// Apply rotation, zoom and reset input to the hovered spatial pane.
        bool setup_camera(const figure& fig, detail::camera& camera, const config& settings)
        {
            auto& [angles, manual_zoom] = camera;
            auto& [elevation, azimuth] = angles;
            const auto& io = ImGui::GetIO();
            const bool hovered = ImGui::IsItemHovered();
            const bool keyboard = settings.can_rotate() && hovered && !ImGui::IsAnyItemActive() && !io.WantTextInput && !io.NavVisible;
            const bool reset = (keyboard && ImGui::IsKeyPressed(ImGuiKey_R, false)) ||
                               (settings.can_rotate() && hovered && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Right));
            if (reset)
                camera = {fig.initial_view()};
            else
            {
                const auto& [dx, dy] = io.MouseDelta;
                if (settings.can_rotate() && ImGui::IsItemActive() && ImGui::IsMouseDown(ImGuiMouseButton_Right))
                {
                    azimuth += dx;
                    elevation += dy;
                }
                if (keyboard)
                {
                    constexpr double degrees_per_second = 90;
                    const double step = degrees_per_second * io.DeltaTime;
                    azimuth += step * (ImGui::IsKeyDown(ImGuiKey_RightArrow) - ImGui::IsKeyDown(ImGuiKey_LeftArrow));
                    elevation += step * (ImGui::IsKeyDown(ImGuiKey_UpArrow) - ImGui::IsKeyDown(ImGuiKey_DownArrow));
                }
                const bool zoom = io.MouseWheel != 0 || (ImGui::IsMouseDown(ImGuiMouseButton_Middle) && dy != 0);
                if (hovered && zoom && settings.can_zoom() && !fig.focus()) manual_zoom = true;
            }
            // Both inputs share these angles. Always prevents a second native rotation.
            if (std::abs(elevation) >= 360) elevation = std::remainder(elevation, 360.);
            if (std::abs(azimuth) >= 360) azimuth = std::remainder(azimuth, 360.);
            ImPlot3D::SetupBoxRotation(elevation, azimuth, false, ImPlot3DCond_Always);
            return reset;
        }

        /// Configure the native plotting context and return whether drawing may proceed.
        bool begin_plot(const figure& fig, ImVec2 size, detail::linked_axes& links, detail::camera& camera, const config& settings)
        {
            const auto title = fig.title().empty() ? "##figure" : fig.title().c_str();
            const auto [mouse, pan, zoom, rotate, show_title, clip, menus, input, canvas] = settings.plot_flags();
            bool reset = false;
            if (fig.spatial())
            {
                int flags = ImPlot3DFlags_NoLegend;
                if (fig.equal_scale()) flags |= ImPlot3DFlags_Equal;
                if (!show_title || canvas) flags |= ImPlot3DFlags_NoTitle;
                if (!mouse || canvas) flags |= ImPlot3DFlags_NoMouseText;
                if (!menus || canvas) flags |= ImPlot3DFlags_NoMenus;
                if (!clip) flags |= ImPlot3DFlags_NoClip;
                if (!input) flags |= ImPlot3DFlags_NoInputs;
                if (!rotate) flags |= ImPlot3DFlags_NoRotate;
                if (!pan) flags |= ImPlot3DFlags_NoPan;
                if (!zoom) flags |= ImPlot3DFlags_NoZoom;
                if (!ImPlot3D::BeginPlot(title, size, flags)) return false;
                const auto [x,y,z] = fig.box_scale();
                ImPlot3D::SetupBoxScale(x,y,z);
                reset = setup_camera(fig, camera, settings);
            }
            else
            {
                int flags = ImPlotFlags_NoLegend;
                if (fig.equal_scale()) flags |= ImPlotFlags_Equal;
                if (!show_title) flags |= ImPlotFlags_NoTitle;
                if (!mouse) flags |= ImPlotFlags_NoMouseText;
                if (!menus) flags |= ImPlotFlags_NoMenus;
                if (!input) flags |= ImPlotFlags_NoInputs;
                if (!zoom) flags |= ImPlotFlags_NoBoxSelect;
                if (canvas) flags |= ImPlotFlags_CanvasOnly;
                if (!ImPlot::BeginPlot(title, size, flags)) return false;
            }
            const auto& [angles, manual] = camera;
            detail::setup_axes(fig, links, settings, manual, reset);
            return true;
        }

        /** Build the full color buffer only on first draw with an active context. */
        void prepare_colors(const figure& fig, detail::figure_cache& cache, ImPlotColormap map)
        {
            auto& [scale, buffers, hidden, camera, labels, extent] = cache;
            const auto& [label, range, scaling] = scale;
            if (!buffers.empty()) return;
            buffers.resize(fig.styles().size());
            for (std::size_t i = 0; i < buffers.size(); ++i)
            {
                const auto& [kind, appearance, mapped] = fig.styles()[i];
                const auto* points = appearance.points();
                if (!mapped && !points) continue;
                const point_style empty;
                const auto& [colors, fills, edges, sizes, opacity] = points ? *points : empty;
                const auto& [name, x, y, z] = *fig.lines()[i];
                const auto n = x.size();
                auto& buffer = buffers[i];
                if (!mapped && colors.empty() && opacity.empty()) continue;
                buffer.reserve(n);
                for (std::size_t j = 0; j < n; ++j)
                {
                    auto color = detail::item_color(appearance, fig.spatial(), static_cast<int>(i), false);
                    if (!colors.empty()) color = detail::rgba(colors[j]);
                    else if (mapped)
                    {
                        const auto& [field, bounds] = *mapped;
                        const auto& [lo, hi] = *range;
                        const double value = field.values()[j];
                        const float t = scaling == plots::scale::logarithmic
                            ? detail::normalize(std::log(value), {std::log(lo), std::log(hi)})
                            : detail::normalize(value, *range);
                        color = ImPlot::SampleColormap(t, map);
                    }
                    auto& [r, g, b, alpha] = color;
                    alpha = appearance.opacity().value_or(1.f) * (opacity.empty() ? 1.f : opacity[j]);
                    buffer.push_back(ImGui::ColorConvertFloat4ToU32(color));
                }
            }
        }

        /** Submit strokes before markers so overlaid points stay visible. */
        void draw_items(const figure& fig, detail::figure_cache& cache, detail::batch& scratch,
                        detail::viewport rect, std::size_t count, bool points, const config& settings)
        {
            auto& [scale, buffers, hidden, camera, labels, extent] = cache;
            for (std::size_t index = 0; index < fig.lines().size(); ++index)
            {
                if (hidden[index]) continue;
                const auto& line = *fig.lines()[index];
                const auto& [label, x, y, z] = line;
                const int n = static_cast<int>(count ? count : x.size());
                auto* colors = buffers[index].empty() ? nullptr : buffers[index].data();
                const detail::drawing item{fig, static_cast<int>(index), n, colors, rect, settings.clipped()};
                if (points)
                {
                    detail::draw_markers(item, scratch);
                    if (!settings.tooltip() && settings.interactive()) hover(label, line.coordinates(), n - 1, fig.times());
                }
                else detail::draw_stroke(item, scratch);
            }
        }

        /// Submit a single pane and return its plot rectangle in screen coordinates.
        detail::viewport draw_figure(const figure& fig, detail::figure_cache& cache, detail::batch& scratch,
                                     detail::linked_axes& links, ImVec2 size, double elapsed, const config& settings)
        {
            auto& [scale, buffers, hidden, camera, labels, extent] = cache;
            const auto& [label, range, scaling] = scale;
            const auto map = detail::colormap_id(fig.colormap(), fig.reversed());
            prepare_colors(fig, cache, map);
            const auto [width, height] = size;
            const auto [spacing, vertical] = ImGui::GetStyle().ItemSpacing;
            const float bar_width = 8 * ImGui::GetFontSize();
            const bool bar = fig.has_colorbar() && range && width > 2 * bar_width + spacing;
            const float plot_width = bar ? width - bar_width - spacing : width;
            detail::viewport rect{};
            ImGui::BeginGroup();
            if (begin_plot(fig, {plot_width, height}, links, camera, settings))
            {
                const auto count = fig.times().empty() ? 0 : fig.visible(elapsed / fig.duration());
                focus_limits(fig, count);
                rect = fig.spatial()
                    ? detail::viewport{ImPlot3D::GetPlotRectPos(), ImPlot3D::GetPlotRectSize()}
                    : detail::viewport{ImPlot::GetPlotPos(), ImPlot::GetPlotSize()};
                if (!fig.guides().empty()) detail::draw_guides(fig, cache, rect, count);
                draw_items(fig, cache, scratch, rect, count, false, settings);
                draw_items(fig, cache, scratch, rect, count, true, settings);
                if (settings.tooltip()) detail::draw_overlay(fig, cache, rect, count);
                // Project with the live axes, then overlay after ImPlot3D flushes its sorted geometry.
                if (!fig.annotations().empty()) detail::project_notes(fig, count, elapsed, labels);
                if (fig.spatial()) ImPlot3D::EndPlot();
                else ImPlot::EndPlot();
                if (!labels.empty()) detail::draw_notes(fig, rect, labels);
                if (bar)
                {
                    const auto [lo, hi] = *range;
                    ImGui::SameLine();
                    ImGui::PushID("colorbar");
                    const auto numbers = fig.color_format();
                    const auto [mode, digits] = numbers;
                    char fmt[12];
                    std::snprintf(fmt, sizeof(fmt), "%%.%d%c", digits, numbers.specifier());
                    if (fig.log_colors()) detail::log_bar(label, lo, hi, {bar_width, height}, map, fmt);
                    else ImPlot::ColormapScale(label.c_str(), lo, hi, {bar_width, height}, fmt, 0, map);
                    ImGui::PopID();
                }
            }
            ImGui::EndGroup();
            return rect;
        }
    }

    /// Own the layout and initialize per-pane state for one playback session.
    playback::playback(matrix layout, config settings)
        : layout_(std::move(layout)), settings_(settings), defaults_(settings)
    {
        settings_.colors().validate();
        if (settings_.panel()) original_ = layout_;
        initialize();
    }

    /// Prepare per-pane caches, shared navigation and legend membership.
    void playback::initialize()
    {
        if (!layout_.size()) throw std::invalid_argument("Add a figure before displaying a matrix");
        figures_.clear();
        legends_.clear();
        links_ = {};
        auto& [x_link, y_link] = links_;
        if (layout_.shares_x()) x_link = initial_link(layout_, 0);
        if (layout_.shares_y()) y_link = initial_link(layout_, 1);

        const bool shared = layout_.shared_legend();
        legends_.resize(shared ? 1 : layout_.size());
        std::unordered_map<std::string_view, std::size_t> labels;
        for (auto& fig : layout_.panes())
        {
            fig.apply_cycle(settings_.colors());
            const auto pane = figures_.size();
            duration_ = std::max(duration_, fig.duration());
            const auto total = fig.lines().size() + fig.guides().size();
            figures_.push_back({fig.color_axis(), {}, std::vector<bool>(total), {fig.initial_view()}, {}, detail::data_bounds(fig)});
            auto& rows = legends_[shared ? 0 : pane];
            for (std::size_t i = 0; i < total; ++i)
            {
                const auto label = detail::entry_name(fig, i);
                if (label.empty()) continue;
                auto row = rows.size();
                if (shared)
                {
                    const auto [position, inserted] = labels.try_emplace(label, rows.size());
                    const auto& [key, index] = *position;
                    row = index;
                }
                if (row == rows.size()) rows.emplace_back();
                rows[row].emplace_back(pane, i);
            }
        }
    }

    /// Submit one frame to the active host context and optionally omit background fills.
    void playback::draw(bool transparent)
    {
        ImGui::PushID(this);
        detail::theme_scope theme(settings_, transparent);
        ImGui::BeginDisabled(!settings_.interactive());
        if (settings_.panel()) controls();
        ImGui::PushID(static_cast<int>(generation_));
        if (duration_ > 0 && settings_.controls())
        {
            if (ImGui::Button(playing_ ? "Pause" : "Play"))
            {
                if (elapsed_ >= duration_) elapsed_ = 0;
                playing_ = !playing_;
            }
            ImGui::SameLine();
            constexpr double start = 0;
            if (ImGui::SliderScalar("Playback", ImGuiDataType_Double, &elapsed_, &start,
                                    &duration_, "%.2f s", ImGuiSliderFlags_AlwaysClamp))
                playing_ = false;
        }
        if (duration_ > 0 && playing_)
        {
            elapsed_ = std::min(duration_, elapsed_ + ImGui::GetIO().DeltaTime);
            if (elapsed_ >= duration_) playing_ = false;
        }

        const auto origin = ImGui::GetCursorScreenPos();
        const auto [left, top] = origin;
        const auto size = ImGui::GetContentRegionAvail();
        const auto [width, height] = size;
        const auto [gap_x, gap_y] = ImGui::GetStyle().ItemSpacing;
        const float dx = layout_.spacing().value_or(gap_x);
        const float dy = layout_.spacing().value_or(gap_y);
        const auto& [x_link, y_link] = links_;
        const bool align_x = x_link && layout_.columns() == 1;
        const bool align_y = y_link && layout_.rows() == 1;
        const bool aligned = (align_x || align_y) && ImPlot::BeginAlignedPlots("##axes", align_x);
        for (std::size_t i = 0; i < layout_.size(); ++i)
        {
            const auto& fig = layout_.figures()[i];
            const auto [x, y, w, h] = layout_.placement(i);
            const float pane_width = w * (width + dx) - dx;
            const float pane_height = h * (height + dy) - dy;
            if (pane_width < 1 || pane_height < 1) continue;
            ImGui::SetCursorScreenPos({left + x * (width + dx), top + y * (height + dy)});
            ImGui::PushID(static_cast<int>(i));
            const auto rect = draw_figure(fig, figures_[i], scratch_, links_, {pane_width, pane_height}, elapsed_, settings_);
            if (!layout_.shared_legend() && settings_.show_legend(fig.legend_visible()))
                detail::draw_legend(layout_, figures_, legends_[i], rect, fig.legend_options(), settings_.colors());
            ImGui::PopID();
        }
        if (aligned) ImPlot::EndAlignedPlots();
        if (layout_.shared_legend() && settings_.show_legend())
            detail::draw_legend(layout_, figures_, legends_.front(), {origin, size}, layout_.legend_options(), settings_.colors());
        ImGui::SetCursorScreenPos(origin);
        ImGui::Dummy({std::max(0.f, width), std::max(0.f, height)});
        ImGui::EndDisabled();
        ImGui::PopID();
        ImGui::PopID();
    }
}
