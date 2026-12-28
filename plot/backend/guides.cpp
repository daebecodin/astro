/** @file
 * Draw reference geometry, scalar scales and the nearest visible sample overlay.
 */
#include "colors.h"
#include "detail/range_views.h"
#include "drawing.h"
#include "stroke.h"
#include <cstdio>
#include <limits>

namespace plots::detail
{
/** Freeze plane extents once for axes without explicit bounds. Never feed them into fitting. */
box_bounds data_bounds(const figure &fig)
{
    box_bounds result{};
    if (!fig.spatial() || fig.guides().empty())
    {
        return result;
    }
    const std::array axes{&fig.xaxis(), &fig.yaxis(), &fig.zaxis()};
    for (std::size_t i = 0; i < axes.size(); ++i)
    {
        const auto &[label, range, mode] = *axes[i];
        if (range)
        {
            result[i] = *range;
            continue;
        }
        limits bounds = empty_range;
        extend_bounds(bounds, fig, i);
        const auto [lo, hi] = bounds;
        if (lo > hi)
        {
            continue;
        }
        result[i] = lo == hi ? expand_constant(lo, mode == scale::logarithmic) : limits{lo, hi};
    }
    return result;
}

namespace
{
/// Draw a constant-coordinate plane across the two remaining axis extents.
void plane(const guide &guide, const box_bounds &bounds)
{
    const auto &[axis, value, label, ink, show] = guide;
    std::array<std::array<double, 4>, 3> coordinates;
    const auto &[a, b] = bounds[(axis + 1) % 3];
    const auto &[c, d] = bounds[(axis + 2) % 3];
    if (a >= b || c >= d)
    {
        return;
    }
    coordinates[axis].fill(value);
    coordinates[(axis + 1) % 3] = {a, b, b, a};
    coordinates[(axis + 2) % 3] = {c, c, d, d};
    const auto &[x, y, z] = coordinates;
    ImPlot3DSpec spec;
    spec.FillColor = rgba(ink.color().value_or(gray));
    spec.FillAlpha = ink.opacity().value_or(style_defaults::plane_opacity);
    spec.Flags =
        ImPlot3DQuadFlags_NoLines | ImPlot3DQuadFlags_NoMarkers | ImPlot3DQuadFlags_NoFit | ImPlot3DQuadFlags_NoLegend;
    ImPlot3D::PlotQuad("##plane", x.data(), y.data(), z.data(), 4, spec);
}

/** Place a label just inside the start of its line, moving it only as needed to stay visible. */
ImVec2 label_position(viewport rect, ImVec2 line, ImVec2 text, bool horizontal)
{
    constexpr float along = 4, above = 2; /* Gaps in pixels beside and above the line. */
    const auto &[left, top] = rect.origin;
    const auto &[x, y] = line;
    const auto &[width, height] = text;
    if (horizontal)
    {
        return {left + along, std::max(top + above, y - height - above)};
    }
    return {std::min(x + along, left + rect.size.x - width - along), top + along};
}

/// Clip a horizontal or vertical reference to the planar viewport.
void reference_line(const guide &guide, viewport rect)
{
    const auto &[axis, value, label, ink, show] = guide;
    const auto &[origin, size] = rect;
    const auto &[left, top] = origin;
    const auto &[w, h] = size;
    const auto [xs, ys] = ImPlot::GetPlotLimits();
    const auto [x0, x1] = xs;
    const auto [y0, y1] = ys;
    const bool horizontal = axis == 1;
    if (horizontal ? value < y0 || value > y1 : value < x0 || value > x1)
    {
        return;
    }
    const auto [x, y] = ImPlot::PlotToPixels(horizontal ? x0 : value, horizontal ? value : y0);
    const auto color =
        with_alpha(ImGui::ColorConvertFloat4ToU32(rgba(ink.color().value_or(gray))),
                   line_alpha(ink));
    auto &list = *ImPlot::GetPlotDrawList();
    stroke path(ink.pattern().value_or(pattern::solid));
    const auto point = [&](double t) {
        return horizontal ? ImVec2{left + float(t) * w, y} : ImVec2{x, top + float(t) * h};
    };
    const float thickness = line_width(ink);
    path.edge(horizontal ? w : h, 0, 1,
              [&](double a, double b) { list.AddLine(point(a), point(b), color, thickness); });
    if (!label.empty())
    {
        const auto position = label_position(rect, {x, y}, ImGui::CalcTextSize(label.c_str()), horizontal);
        list.AddText(position, color, label.c_str());
    }
}
} // namespace

/// Draw reference lines or spatial planes within the current view.
void draw_guides(const figure &fig, const figure_cache &cache, viewport rect, std::size_t count)
{
    const auto &[scale, buffers, hidden, camera, labels, extent] = cache;
    auto bounds = extent;
    if (fig.spatial() && fig.focus())
    {
        const auto &[index, r] = *fig.focus();
        const auto coords = fig.lines()[index]->coordinates();
        for (std::size_t i = 0; i < coords.size(); ++i)
        {
            bounds[i] = around(coords[i][latest_sample(count, coords[i].size())], r);
        }
    }
    if (!fig.spatial())
    {
        ImPlot::PushPlotClipRect();
    }
    for (const auto &[i, guide] : enumerate(fig.guides()))
    {
        if (hidden[fig.lines().size() + i])
        {
            continue;
        }
        if (fig.spatial())
        {
            plane(guide, bounds);
        }
        else
        {
            reference_line(guide, rect);
        }
    }
    if (!fig.spatial())
    {
        ImPlot::PopPlotClipRect();
    }
}

namespace
{
/** The sample closest to the pointer and where it appears on the screen. */
struct picked_sample
{
    std::size_t item, index;
    ImVec2 pixel;
};

/// Select the samples of a dataset that are drawn, or nothing when it is invisible.
std::optional<marked_samples> drawn_samples(const figure &fig, std::size_t item)
{
    const auto &[name, x, y, z] = *fig.lines()[item];
    const auto &settings = fig.styles()[item];
    const auto &[kind, ink, mapped] = settings;
    const bool stroked = kind == primitive::line && ink.pattern() != pattern::none && ink.opacity() != 0.f;
    if (stroked)
    {
        return marked_samples{};
    }
    if (ink.marker() == marker::none || marker_alpha(ink) == 0 || hides_endpoint(fig, settings, x.size()))
    {
        return std::nullopt;
    }
    return marked_samples{ink.marker_offset().value_or(0), ink.marker_every().value_or(1)};
}

/// Borrow the per-sample opacity, empty when every sample shares one.
std::span<const float> sample_opacity(const item_appearance &ink)
{
    const auto *points = ink.points();
    if (!points)
    {
        return {};
    }
    const auto &[colors, fills, edges, sizes, opacity] = *points;
    return opacity;
}

/** Find the visible sample nearest to the pointer, in projected pixels, across all datasets. */
std::optional<picked_sample> nearest_sample(const figure &fig, const std::vector<bool> &hidden, viewport rect,
                                            std::size_t count, ImVec2 mouse)
{
    double best = std::numeric_limits<double>::infinity();
    std::optional<picked_sample> nearest;
    for (std::size_t item = 0; item < fig.lines().size(); ++item)
    {
        const auto selection = hidden[item] ? std::nullopt : drawn_samples(fig, item);
        if (!selection)
        {
            continue;
        }
        const auto &[start, stride] = *selection;
        const auto [x, y, z] = fig.lines()[item]->coordinates();
        const auto &[kind, ink, mapped] = fig.styles()[item];
        const auto opacity = sample_opacity(ink);
        for (const auto i : strided_indices(start, count ? count : x.size(), stride))
        {
            const double depth = fig.spatial() ? z[i] : 0;
            if ((!opacity.empty() && opacity[i] == 0) || !inside(fig, {x[i], y[i], depth}, count))
            {
                continue;
            }
            const auto pixel = project(fig, x[i], y[i], depth);
            const double distance = squared_distance(pixel, mouse);
            if (rect.contains(pixel) && distance < best)
            {
                best = distance;
                nearest = {item, i, pixel};
            }
        }
    }
    return nearest;
}

/// List the time, coordinates and extra field of one sample.
void sample_tooltip(const figure &fig, std::size_t item, std::size_t sample)
{
    if (!ImGui::BeginTooltip())
    {
        return;
    }
    const auto &[name, x, y, z] = *fig.lines()[item];
    ImGui::Text("%s  [%zu]", name.c_str(), sample);
    const auto row = [&](const char *axis, const series &data) {
        ImGui::Text("%s = %.8g %s", axis, data.values()[sample], data.unit().c_str());
    };
    if (!fig.times().empty())
    {
        row("t", fig.clock());
    }
    row("x", x);
    row("y", y);
    if (fig.spatial())
    {
        row("z", z);
    }
    const auto &[kind, ink, mapping] = fig.styles()[item];
    if (const auto *extra = ink.tooltip())
    {
        row(extra->name().c_str(), *extra);
    }
    ImGui::EndTooltip();
}
} // namespace

/** Connect the pointer to the nearest visible sample and describe it. */
void draw_overlay(const figure &fig, const figure_cache &cache, viewport rect, std::size_t count)
{
    if (!ImGui::IsWindowHovered() || !ImGui::IsMouseHoveringRect(rect.origin, rect.end()))
    {
        return;
    }
    const auto mouse = ImGui::GetMousePos();
    const auto &[scale, buffers, hidden, camera, labels, extent] = cache;
    const auto nearest = nearest_sample(fig, hidden, rect, count, mouse);
    if (!nearest)
    {
        return;
    }
    constexpr float thickness = 1.5f;
    const auto &[item, sample, pixel] = *nearest;
    ImGui::GetWindowDrawList()->AddLine(mouse, pixel, ImGui::GetColorU32(ImGuiCol_SliderGrab), thickness);
    sample_tooltip(fig, item, sample);
}
} // namespace plots::detail

namespace plots::detail
{
/** Label the original values on an evenly spaced log-domain ramp. */
void log_bar(const std::string &label, double lo, double hi, ImVec2 size, int map, const char *fmt)
{
    const viewport rect{ImGui::GetCursorScreenPos(), size};
    const auto &[x, y] = rect.origin;
    const auto font = ImGui::GetFontSize();
    const float height = size.y - 3 * font;
    auto &list = *ImGui::GetWindowDrawList();
    list.PushClipRect(rect.origin, rect.end(), true);
    const auto ink = ImGui::GetColorU32(ImGuiCol_Text);
    list.AddText({x, y}, ink, label.c_str());
    if (height > 0)
    {
        const auto paint = [&](float t) { return ImGui::ColorConvertFloat4ToU32(ImPlot::SampleColormap(t, map)); };
        constexpr int bands = 128; /* Enough strips for the color ramp to look continuous. */
        const auto ramp = [&](float t) { return y + 2 * font + t * height; };
        for (int i = 0; i < bands; ++i)
        {
            const float t = float(i) / bands, u = float(i + 1) / bands;
            const auto a = paint(1 - t), b = paint(1 - u);
            list.AddRectFilledMultiColor({x, ramp(t)}, {x + font, ramp(u)}, a, a, b,
                                         b);
        }
        const int steps = std::clamp(int(height / (2 * font)), 1, 5);
        for (int i = 0; i <= steps; ++i)
        {
            const float t = float(i) / steps;
            char value[48];
            std::snprintf(value, sizeof(value), fmt, interpolate(hi, lo, t, scale::logarithmic));
            list.AddText({x + 1.3f * font, y + 1.5f * font + t * height}, ink, value);
        }
    }
    list.PopClipRect();
    ImGui::Dummy(size);
}
} // namespace plots::detail
