/** @file
 * Map marker presets to native symbols and render custom 2D glyphs in screen pixels.
 */
#include "colors.h"
#include "drawing.h"

#include <numbers>

namespace plots::detail
{
/** Shared geometry for 2D plot symbols and legend samples. */
void draw_symbol(ImDrawList &list, ImVec2 center, marker shape, const style &appearance, ImU32 color, float radius)
{
    if (shape == marker::none)
    {
        return;
    }
    const auto [x, y] = center;
    const auto alpha = marker_alpha(appearance);
    const auto paint = [&](std::optional<rgb> value) {
        return with_alpha(value.transform(packed).value_or(color), alpha);
    };
    const auto edge = paint(appearance.marker_edge());
    const auto fill = appearance.is_hollow() ? 0u : paint(appearance.marker_fill());
    const float width = appearance.marker_width().value_or(line_width(appearance));
    const auto bar = [&](float dx, float dy) { list.AddLine({x - dx, y - dy}, {x + dx, y + dy}, edge, width); };
    constexpr float pi = std::numbers::pi_v<float>;
    constexpr float diagonal = .707f;  /* 1/√2, so a cross reaches the same radius as a plus. */
    constexpr float star_inner = .42f; /* Inner corners of a star relative to its points. */
    int count = 0;
    float angle = -pi / 2;
    switch (shape)
    {
    case marker::none:
        return;
    case marker::circle:
        list.AddCircleFilled(center, radius, fill);
        list.AddCircle(center, radius, edge, 0, width);
        return;
    case marker::vertical:
        bar(0, radius);
        return;
    case marker::horizontal:
        bar(radius, 0);
        return;
    case marker::plus:
    case marker::asterisk:
        bar(0, radius);
        bar(radius, 0);
        if (shape == marker::plus)
        {
            return;
        }
        [[fallthrough]];
    case marker::cross:
        bar(radius * diagonal, radius * diagonal);
        bar(radius * diagonal, -radius * diagonal);
        return;
    case marker::square:
        count = 4;
        angle = pi / 4;
        radius *= 1.414f; /* √2 makes the half side equal the radius. */
        break;
    case marker::diamond:
        count = 4;
        break;
    case marker::up:
        count = 3;
        break;
    case marker::down:
        count = 3;
        angle = pi / 2;
        break;
    case marker::left:
        count = 3;
        angle = pi;
        break;
    case marker::right:
        count = 3;
        angle = 0;
        break;
    case marker::star:
        count = 10;
        break;
    case marker::pentagon:
        count = 5;
        break;
    case marker::hexagon:
        count = 6;
        break;
    }
    std::array<ImVec2, 10> points;
    for (int i = 0; i < count; ++i)
    {
        const float theta = angle + 2 * pi * i / count;
        const float r = shape == marker::star && i % 2 ? star_inner * radius : radius;
        points[i] = on_circle(center, r, theta);
    }
    if (shape == marker::star)
    {
        list.AddConcavePolyFilled(points.data(), count, fill);
    }
    else
    {
        list.AddConvexPolyFilled(points.data(), count, fill);
    }
    list.AddPolyline(points.data(), count, edge, width, ImDrawFlags_Closed);
}

namespace
{
/** Number of samples from start up to, but not including, end when taking every stride-th one. */
constexpr int stride_count(int start, int end, int stride) noexcept
{
    return 1 + (end - 1 - start) / stride;
}

/// Resolve the marker style at a given sample index.
style point_ink(const item_appearance &appearance, std::size_t i)
{
    style ink = appearance;
    if (const auto *points = appearance.points())
    {
        const auto &[colors, fills, edges, sizes, opacity] = *points;
        if (!fills.empty() && !ink.is_hollow())
        {
            ink.marker_fill(fills[i]);
        }
        if (!edges.empty())
        {
            ink.marker_edge(edges[i]);
        }
        if (!sizes.empty())
        {
            ink.marker_size(sizes[i]);
        }
        if (!opacity.empty())
        {
            ink.marker_opacity(sample_alpha(marker_alpha(appearance), opacity, i));
        }
    }
    return ink;
}

/// Project and clip custom planar symbols at the requested sampling stride.
void symbols_2d(const drawing &item, marker shape, std::size_t start, std::size_t stride)
{
    const auto &[fig, index, count, colors, rect, clip] = item;
    const auto &[kind, appearance, mapped] = item.settings();
    const auto [x, y, z] = item.coordinates();
    auto &list = *ImGui::GetWindowDrawList();
    const auto radius = marker_radius(appearance);
    const auto base = ImGui::ColorConvertFloat4ToU32(item_color(appearance, false, index, true));
    if (clip)
    {
        list.PushClipRect(rect.origin, rect.end(), true);
    }
    for (std::size_t i = start; i < static_cast<std::size_t>(count); i += stride)
    {
        const auto center = ImPlot::PlotToPixels(x[i], y[i]);
        if (!rect.contains(center))
        {
            continue;
        }
        auto ink = point_ink(appearance, i);
        draw_symbol(list, center, shape, ink, colors ? colors[i] : base, ink.marker_size().value_or(radius));
    }
    if (clip)
    {
        list.PopClipRect();
    }
}
} // namespace

/// Render selected symbols with per-sample overrides and native spatial depth sorting.
void draw_markers(const drawing &item, batch &scratch)
{
    const auto &[fig, index, count, colors, rect, clip] = item;
    const auto &[kind, appearance, mapped] = item.settings();
    const auto shape = appearance.marker().value_or(marker::circle);
    if (shape == marker::none || marker_alpha(appearance) == 0)
    {
        return;
    }
    const bool endpoint =
        kind == primitive::line && !appearance.marker() && !appearance.marker_every() && !appearance.marker_offset();
    if (endpoint && fig.times().empty() && count > 1)
    {
        return;
    }
    const int start = endpoint ? count - 1 : appearance.marker_offset().value_or(0);
    const int stride = appearance.marker_every().value_or(1);
    if (start >= count)
    {
        return;
    }
    if (!fig.spatial() && marker_id(shape, false) == ImPlotMarker_None)
    {
        symbols_2d(item, shape, start, stride);
        return;
    }

    const auto [x, y, z] = item.coordinates();
    auto *xs = x.data() + start;
    auto *ys = y.data() + start;
    auto *zs = fig.spatial() ? z.data() + start : nullptr;
    const int n = stride_count(start, count, stride);
    const bool custom = appearance.points() || (colors && appearance.marker_opacity());
    scratch.clear();
    auto &[sx, sy, sz, ink, fills, edges, sizes] = scratch;
    const auto base = ImGui::ColorConvertFloat4ToU32(item_color(appearance, fig.spatial(), index, true));
    if (stride != 1 || custom)
    {
        for (std::size_t i = start; i < static_cast<std::size_t>(count); i += stride)
        {
            if (stride != 1)
            {
                sx.push_back(x[i]);
                sy.push_back(y[i]);
                if (fig.spatial())
                {
                    sz.push_back(z[i]);
                }
            }
            if (custom)
            {
                const auto local = point_ink(appearance, i);
                const auto paint = [&](std::optional<rgb> value) {
                    /* Prefer an explicit edge or fill color, then the mapped color, then the series color. */
                    const auto ink = value.transform(packed).value_or(colors ? colors[i] : base);
                    return with_alpha(ink, marker_alpha(local));
                };
                sizes.push_back(marker_radius(local));
                edges.push_back(paint(local.marker_edge()));
                fills.push_back(local.is_hollow() ? 0 : paint(local.marker_fill()));
            }
            else if (colors)
            {
                ink.push_back(colors[i]);
            }
        }
        if (stride != 1)
        {
            xs = sx.data();
            ys = sy.data();
            zs = sz.data();
        }
    }
    auto *paint = !colors || custom ? nullptr : stride == 1 ? colors + start : ink.data();
    const auto submit = [&]<class Spec>() {
        auto spec = specification<Spec>(appearance, paint, true, index);
        if (custom)
        {
            spec.MarkerSizes = sizes.data();
            spec.MarkerLineColors = edges.data();
            if (!appearance.is_hollow())
            {
                spec.MarkerFillColors = fills.data();
            }
        }
        if constexpr (std::same_as<Spec, ImPlot3DSpec>)
        {
            spec.Flags = ImPlot3DScatterFlags_NoFit;
            ImPlot3D::PlotScatter(item.name(), xs, ys, zs, n, spec);
        }
        else
        {
            spec.Flags = ImPlotItemFlags_NoFit;
            if (!clip)
            {
                spec.Flags |= ImPlotScatterFlags_NoClip;
            }
            ImPlot::PlotScatter(item.name(), xs, ys, n, spec);
        }
    };
    if (fig.spatial())
    {
        submit.operator()<ImPlot3DSpec>();
    }
    else
    {
        submit.operator()<ImPlotSpec>();
    }
}
} // namespace plots::detail
