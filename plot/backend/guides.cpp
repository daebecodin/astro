/** @file
 * Draw reference geometry, scalar scales and the nearest visible sample overlay.
 */
#include "drawing.h"
#include "colors.h"
#include "stroke.h"
#include <limits>
#include <cstdio>

namespace plots::detail
{
    /** Freeze plane extents once for axes without explicit bounds. Never feed them into fitting. */
    box_bounds data_bounds(const figure& fig)
    {
        box_bounds result{};
        if (!fig.spatial() || fig.guides().empty()) return result;
        const std::array axes{&fig.xaxis(), &fig.yaxis(), &fig.zaxis()};
        for (std::size_t i = 0; i < axes.size(); ++i)
        {
            const auto& [label, range, mode] = *axes[i];
            if (range) { result[i] = *range; continue; }
            constexpr double infinity = std::numeric_limits<double>::infinity();
            limits bounds{infinity, -infinity};
            extend_bounds(bounds, fig, i);
            const auto [lo, hi] = bounds;
            if (lo > hi) continue;
            result[i] = lo == hi ? expand_constant(lo, mode == scale::logarithmic) : limits{lo, hi};
        }
        return result;
    }

    namespace
    {
        /// Draw a constant-coordinate plane across the two remaining axis extents.
        void plane(const guide& guide, const box_bounds& bounds)
        {
            const auto& [axis, value, label, ink, show] = guide;
            std::array<std::array<double, 4>, 3> coordinates;
            const auto& [a, b] = bounds[(axis+1)%3];
            const auto& [c, d] = bounds[(axis+2)%3];
            if (a >= b || c >= d) return;
            coordinates[axis].fill(value);
            coordinates[(axis+1)%3] = {a,b,b,a};
            coordinates[(axis+2)%3] = {c,c,d,d};
            const auto& [x,y,z] = coordinates;
            ImPlot3DSpec spec;
            spec.FillColor = rgba(ink.color().value_or(gray));
            spec.FillAlpha = ink.opacity().value_or(.16f);
            spec.Flags = ImPlot3DQuadFlags_NoLines | ImPlot3DQuadFlags_NoMarkers |
                         ImPlot3DQuadFlags_NoFit | ImPlot3DQuadFlags_NoLegend;
            ImPlot3D::PlotQuad("##plane", x.data(), y.data(), z.data(), 4, spec);
        }

        /// Clip a horizontal or vertical reference to the planar viewport.
        void reference_line(const guide& guide, viewport rect)
        {
            const auto& [axis, value, label, ink, show] = guide;
            const auto& [origin, size] = rect;
            const auto& [left, top] = origin;
            const auto& [w, h] = size;
            const auto [xs, ys] = ImPlot::GetPlotLimits();
            const auto [x0, x1] = xs;
            const auto [y0, y1] = ys;
            const bool horizontal = axis == 1;
            if (horizontal ? value < y0 || value > y1 : value < x0 || value > x1) return;
            const auto [x, y] = ImPlot::PlotToPixels(horizontal ? x0 : value, horizontal ? value : y0);
            const auto color = with_alpha(ImGui::ColorConvertFloat4ToU32(rgba(ink.color().value_or(gray))),
                                          ink.opacity().value_or(1));
            auto& list = *ImPlot::GetPlotDrawList();
            stroke path(ink.pattern().value_or(pattern::solid));
            const auto point = [&](double t) {
                return horizontal ? ImVec2{left + float(t)*w, y} : ImVec2{x, top + float(t)*h};
            };
            path.edge(horizontal ? w : h, 0, 1, [&](double a, double b) {
                list.AddLine(point(a), point(b), color, ink.width().value_or(1));
            });
            if (!label.empty())
            {
                const auto [width, height] = ImGui::CalcTextSize(label.c_str());
                const float tx = horizontal ? left+4 : std::min(x+4, left+w-width-4);
                const float ty = horizontal ? std::max(top+2, y-height-2) : top+4;
                list.AddText({tx, ty}, color, label.c_str());
            }
        }
    }

    /// Draw reference lines or spatial planes within the current view.
    void draw_guides(const figure& fig, const figure_cache& cache, viewport rect, std::size_t count)
    {
        const auto& [scale, buffers, hidden, camera, labels, extent] = cache;
        auto bounds = extent;
        if (fig.spatial() && fig.focus())
        {
            const auto& [index, r] = *fig.focus();
            const auto coords = fig.lines()[index]->coordinates();
            for (std::size_t i = 0; i < coords.size(); ++i)
            {
                const auto v = count ? coords[i][count-1] : coords[i].back();
                bounds[i] = {v-r, v+r};
            }
        }
        if (!fig.spatial()) ImPlot::PushPlotClipRect();
        for (std::size_t i = 0; i < fig.guides().size(); ++i)
        {
            if (hidden[fig.lines().size()+i]) continue;
            if (fig.spatial()) plane(fig.guides()[i], bounds);
            else reference_line(fig.guides()[i], rect);
        }
        if (!fig.spatial()) ImPlot::PopPlotClipRect();
    }

    /** Pick a single visible sample in projected pixels across all visible datasets. */
    void draw_overlay(const figure& fig, const figure_cache& cache, viewport rect, std::size_t count)
    {
        const auto& [origin, size] = rect;
        const auto& [left, top] = origin;
        const auto& [w, h] = size;
        const ImVec2 end{left+w, top+h};
        if (!ImGui::IsWindowHovered() || !ImGui::IsMouseHoveringRect(origin, end)) return;
        const auto mouse = ImGui::GetMousePos();
        const auto [mx, my] = mouse;
        const auto& [scale, buffers, hidden, camera, labels, extent] = cache;
        double best = std::numeric_limits<double>::infinity();
        std::size_t item{}, sample{};
        ImVec2 pixel{};
        for (std::size_t i = 0; i < fig.lines().size(); ++i)
        {
            if (hidden[i]) continue;
            const auto [x,y,z] = fig.lines()[i]->coordinates();
            const auto& [kind, ink, mapped] = fig.styles()[i];
            const bool scatter = kind == primitive::scatter;
            const bool markers_only = scatter || ink.pattern() == pattern::none || ink.opacity() == 0.f;
            if (markers_only && (ink.marker() == marker::none || marker_alpha(ink) == 0)) continue;
            if (markers_only && !scatter && !ink.marker() && !ink.marker_every() && !ink.marker_offset() &&
                fig.times().empty() && x.size() > 1) continue;
            std::span<const float> opacity;
            if (const auto* points = ink.points())
            {
                const auto& [colors, fills, edges, sizes, alpha] = *points;
                opacity = alpha;
            }
            const auto first = markers_only ? ink.marker_offset().value_or(0) : 0;
            const auto stride = markers_only ? ink.marker_every().value_or(1) : 1;
            for (std::size_t j = first; j < (count ? count : x.size()); j += stride)
            {
                if (!opacity.empty() && opacity[j] == 0) continue;
                const double depth = fig.spatial() ? z[j] : 0;
                if (!inside(fig, {x[j],y[j],depth}, count)) continue;
                const auto point = project(fig, x[j], y[j], depth);
                const auto [px,py] = point;
                if (!(px >= left && py >= top && px <= left+w && py <= top+h)) continue;
                const double dx = px-mx, dy = py-my;
                const double distance = dx*dx + dy*dy;
                if (distance >= best) continue;
                best = distance;
                item = i;
                sample = j;
                pixel = point;
            }
        }
        if (!std::isfinite(best)) return;
        const auto& [name, x, y, z] = *fig.lines()[item];
        ImGui::GetWindowDrawList()->AddLine(mouse, pixel, ImGui::GetColorU32(ImGuiCol_SliderGrab), 1.5f);
        if (ImGui::BeginTooltip())
        {
            ImGui::Text("%s  [%zu]", name.c_str(), sample);
            const auto row = [&](const char* axis, const series& data) {
                ImGui::Text("%s = %.8g %s", axis, data.values()[sample], data.unit().c_str());
            };
            if (!fig.times().empty()) row("t", fig.clock());
            row("x", x);
            row("y", y);
            if (fig.spatial()) row("z", z);
            const auto& [kind, ink, mapping] = fig.styles()[item];
            if (const auto* extra = ink.tooltip()) row(extra->name().c_str(), *extra);
            ImGui::EndTooltip();
        }
    }
}

namespace plots::detail
{
    /** Label the original values on an evenly spaced log-domain ramp. */
    void log_bar(const std::string& label, double lo, double hi, ImVec2 size, int map, const char* fmt)
    {
        const auto [x,y] = ImGui::GetCursorScreenPos();
        const auto [w,h] = size;
        const auto font = ImGui::GetFontSize();
        const float height = h-3*font;
        auto& list = *ImGui::GetWindowDrawList();
        list.PushClipRect({x,y},{x+w,y+h},true);
        const auto ink = ImGui::GetColorU32(ImGuiCol_Text);
        list.AddText({x,y},ink,label.c_str());
        if (height > 0)
        {
            const auto paint = [&](float t) { return ImGui::ColorConvertFloat4ToU32(ImPlot::SampleColormap(t,map)); };
            for (int i = 0; i < 128; ++i)
            {
                const float t = i/128.f, u = (i+1)/128.f;
                const auto a = paint(1-t), b = paint(1-u);
                list.AddRectFilledMultiColor({x,y+2*font+t*height},{x+font,y+2*font+u*height},a,a,b,b);
            }
            const int steps = std::clamp(int(height/(2*font)),1,5);
            for (int i = 0; i <= steps; ++i)
            {
                const float t = float(i)/steps;
                char value[48];
                std::snprintf(value,sizeof(value),fmt,std::exp(std::lerp(std::log(hi),std::log(lo),double(t))));
                list.AddText({x+1.3f*font,y+1.5f*font+t*height},ink,value);
            }
        }
        list.PopClipRect();
        ImGui::Dummy(size);
    }
}
