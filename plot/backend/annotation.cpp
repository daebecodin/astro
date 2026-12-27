/** @file
 * Project and draw time-filtered labels, leader arrows and rotated text.
 */
#include "drawing.h"
#include "colors.h"
#include <numbers>

namespace plots::detail
{
    namespace
    {
        /// Check a projected coordinate against any explicit axis limits.
        bool in_range(const axis& settings, double value)
        {
            const auto& [label, range, scaling] = settings;
            if (!range) return true;
            const auto& [lo, hi] = *range;
            return lo <= value && value <= hi;
        }

        /// Draw a leader pointing to the annotation anchor.
        void arrow(ImDrawList& list, ImVec2 tip, ImVec2 offset, ImU32 ink)
        {
            const auto& [x, y] = tip;
            const auto& [dx, dy] = offset;
            const float length = std::hypot(dx, dy);
            if (length == 0) return;
            const float scale = std::min(1.f, 7.f / length);
            const float u = dx * scale, v = dy * scale;
            list.AddLine({x + dx, y + dy}, tip, ink);
            list.AddTriangleFilled(tip, {x + u - .45f*v, y + v + .45f*u},
                                       {x + u + .45f*v, y + v - .45f*u}, ink);
        }

        // Extend the box away from the anchor, centering it on axes with no offset.
        /// Choose the text edge adjacent to the anchor based on the offset direction.
        float edge(float anchor, float delta, float extent)
        {
            if (delta == 0) return anchor - extent / 2;
            return anchor + delta - (delta < 0 ? extent : 0);
        }

        /// Render one label and its optional border, background and leader.
        void draw_note(ImDrawList& list, const note& label, ImVec2 anchor)
        {
            const auto& [point, text, style, start, end] = label;
            const auto& [x, y] = anchor;
            const auto [dx, dy] = style.offset();
            const auto ink = [&](std::optional<rgb> color) {
                auto value = color ? rgba(*color) : ImGui::GetStyleColorVec4(ImGuiCol_Text);
                auto& [red, green, blue, alpha] = value;
                alpha *= style.opacity();
                return ImGui::GetColorU32(value);
            };
            const auto color = ink(style.color());
            const auto size = style.size().value_or(ImGui::GetFontSize());
            auto* font = ImGui::GetFont();
            const auto [width, height] = font->CalcTextSizeA(size, std::numeric_limits<float>::max(), 0, text.c_str());
            constexpr float pad = 3;
            const float w = width + 2*pad, h = height + 2*pad;
            const float left = edge(x, dx, w), top = edge(y, dy, h);
            const ImVec2 lo{left, top}, hi{left + w, top + h};
            if (style.has_arrow()) arrow(list, anchor, {dx, dy}, color);
            const int begin = list.VtxBuffer.Size;
            if (style.background()) list.AddRectFilled(lo, hi, ink(style.background()));
            if (style.border()) list.AddRect(lo, hi, ink(style.border()));
            list.AddText(font, size, {left + pad, top + pad}, color, text.c_str());
            if (style.angle() == 0) return;
            const float theta = std::remainder(style.angle(), 360.f) * std::numbers::pi_v<float> / 180;
            const float c = std::cos(theta), s = std::sin(theta);
            const float cx = x + dx, cy = y + dy;
            for (int i = begin; i < list.VtxBuffer.Size; ++i)
            {
                auto& [pos, uv, tint] = list.VtxBuffer[i];
                const auto [px, py] = pos;
                pos = {cx + c*(px-cx) + s*(py-cy), cy - s*(px-cx) + c*(py-cy)};
            }
        }
    }

    /// Check explicit bounds or the current endpoint tracking window.
    bool inside(const figure& fig, const std::array<double, 3>& point, std::size_t count)
    {
        const auto& [x, y, z] = point;
        if (!fig.focus())
            return in_range(fig.xaxis(), x) && in_range(fig.yaxis(), y) &&
                   (!fig.spatial() || in_range(fig.zaxis(), z));

        const auto& [index, radius] = *fig.focus();
        const auto [xs, ys, zs] = fig.lines()[index]->coordinates();
        const auto i = count ? count - 1 : xs.size() - 1;
        return std::abs(x - xs[i]) <= radius && std::abs(y - ys[i]) <= radius &&
               (!fig.spatial() || std::abs(z - zs[i]) <= radius);
    }

    /// Convert data coordinates to screen pixels using the active 2D or 3D projection.
    ImVec2 project(const figure& fig, double x, double y, double z)
    {
        return fig.spatial() ? ImPlot3D::PlotToPixels(x, y, z) : ImPlot::PlotToPixels(x, y);
    }

    /// Cache visible annotation anchors while the native plot projection is active.
    void project_notes(const figure& fig, std::size_t count, double elapsed, std::vector<projected_note>& output)
    {
        output.clear();
        const auto& notes = fig.annotations();
        output.reserve(notes.size());
        std::optional<double> time;
        if (!fig.times().empty()) time = fig.time_at(elapsed / fig.duration());
        for (std::size_t i = 0; i < notes.size(); ++i)
        {
            const auto& [point, text, style, start, end] = notes[i];
            if (!notes[i].visible(time) || !inside(fig, point, count) || style.opacity() == 0) continue;
            const auto& [x, y, z] = point;
            const auto [px, py] = project(fig, x, y, z);
            if (std::isfinite(px) && std::isfinite(py)) output.push_back({i, px, py});
        }
    }

    /// Render projected annotations in the current pane's clipping rectangle.
    void draw_notes(const figure& fig, viewport rect, std::span<const projected_note> labels)
    {
        const auto& [origin, size] = rect;
        const auto& [left, top] = origin;
        const auto& [width, height] = size;
        auto& list = *ImGui::GetWindowDrawList();
        list.PushClipRect(origin, {left + width, top + height}, true);
        for (const auto& [index, x, y] : labels)
            if (left <= x && x <= left + width && top <= y && y <= top + height)
                draw_note(list, fig.annotations()[index], {x, y});
        list.PopClipRect();
    }
}
