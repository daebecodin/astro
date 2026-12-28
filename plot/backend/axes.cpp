/** @file
 * Translate common axis settings into ImPlot and ImPlot3D setup calls.
 */
#include "detail/flags.h"
#include "drawing.h"
#include <cstdio>
#include <implot.h>
#include <implot3d.h>

namespace plots::detail
{
namespace
{
/// Format a tick into the supplied bounded native buffer.
int format_tick(double value, char *buffer, int capacity, void *user)
{
    if (capacity <= 0)
    {
        return 0;
    }
    const auto &settings = *static_cast<const tick_format *>(user);
    const auto &[mode, precision] = settings;
    const char fmt[]{'%', '.', '*', settings.specifier(), '\0'};
    return std::clamp(std::snprintf(buffer, capacity, fmt, precision, value), 0, capacity - 1);
}

/// Apply explicit tick positions, text and precision to a native axis.
template <bool spatial> void setup_ticks(int id, const axis_options &options)
{
    const auto &[fit, invert, bounds, span, ticks, numbers] = options;
    if (numbers)
    {
        // Both callback APIs take void*. The formatter only reads these settings.
        auto *data = const_cast<tick_format *>(&*numbers);
        if constexpr (spatial)
        {
            ImPlot3D::SetupAxisFormat(id, format_tick, data);
        }
        else
        {
            ImPlot::SetupAxisFormat(id, format_tick, data);
        }
    }
    if (ticks)
    {
        const auto &[positions, labels_text, keep, names] = *ticks;
        const auto n = static_cast<int>(positions.size());
        const auto *strings = names.empty() ? nullptr : names.data();
        if constexpr (spatial)
        {
            ImPlot3D::SetupAxisTicks(id, positions.data(), n, strings, keep);
        }
        else
        {
            ImPlot::SetupAxisTicks(id, positions.data(), n, strings, keep);
        }
    }
}

/// Translate decorations and fitting into the flags of the selected library.
template <bool spatial> int axis_flags(const config &settings, bool grid, bool invert, bool fit)
{
    const auto [labels, marks, values, canvas] = settings.decorations();
    const auto either = [](int in_space, int in_plane) { return spatial ? in_space : in_plane; };
    return combine_flags({{!grid, either(ImPlot3DAxisFlags_NoGridLines, ImPlotAxisFlags_NoGridLines)},
                          {!labels || canvas, either(ImPlot3DAxisFlags_NoLabel, ImPlotAxisFlags_NoLabel)},
                          {!marks || canvas, either(ImPlot3DAxisFlags_NoTickMarks, ImPlotAxisFlags_NoTickMarks)},
                          {!values || canvas, either(ImPlot3DAxisFlags_NoTickLabels, ImPlotAxisFlags_NoTickLabels)},
                          {invert, either(ImPlot3DAxisFlags_Invert, ImPlotAxisFlags_Invert)},
                          {fit, either(ImPlot3DAxisFlags_AutoFit, ImPlotAxisFlags_AutoFit)}});
}

/// Select a linear, logarithmic or symmetric logarithmic transform.
template <bool spatial> void setup_scale(int id, scale mode)
{
    const bool log = mode == scale::logarithmic, symmetric = mode == scale::symlog;
    if constexpr (spatial)
    {
        ImPlot3D::SetupAxisScale(id, log         ? ImPlot3DScale_Log10
                                     : symmetric ? ImPlot3DScale_SymLog
                                                 : ImPlot3DScale_Linear);
    }
    else
    {
        ImPlot::SetupAxisScale(id, log ? ImPlotScale_Log10 : symmetric ? ImPlotScale_SymLog : ImPlotScale_Linear);
    }
}

/// Restrict how far an axis can pan and zoom.
template <bool spatial> void setup_constraints(int id, const axis_options &options)
{
    const auto &[fit, invert, bounds, span, ticks, numbers] = options;
    if (bounds)
    {
        const auto &[lo, hi] = *bounds;
        if constexpr (spatial)
        {
            ImPlot3D::SetupAxisLimitsConstraints(id, lo, hi);
        }
        else
        {
            ImPlot::SetupAxisLimitsConstraints(id, lo, hi);
        }
    }
    if (span)
    {
        const auto &[lo, hi] = *span;
        if constexpr (spatial)
        {
            ImPlot3D::SetupAxisZoomConstraints(id, lo, hi);
        }
        else
        {
            ImPlot::SetupAxisZoomConstraints(id, lo, hi);
        }
    }
}

/// Follow a planar axis shared between panes. A locked link ignores navigation.
void setup_link(int id, axis_link &link)
{
    auto &[extent, locked] = link;
    auto &[lo, hi] = extent;
    if (locked)
    {
        ImPlot::SetupAxisLimits(id, lo, hi, ImPlotCond_Always);
    }
    else
    {
        ImPlot::SetupAxisLinks(id, &lo, &hi);
    }
}

/// Hold an axis at its explicit range.
template <bool spatial> void setup_range(int id, const limits &range)
{
    const auto &[lo, hi] = range;
    if constexpr (spatial)
    {
        ImPlot3D::SetupAxisLimits(id, lo, hi, ImPlot3DCond_Always);
    }
    else
    {
        ImPlot::SetupAxisLimits(id, lo, hi, ImPlotCond_Always);
    }
}

/// Resolve decorations, transforms, limits and navigation for a single axis. Only planar axes can be linked.
template <bool spatial>
void setup(int id, const axis &axis, const axis_options &options, const config &settings, bool grid, bool automatic,
           std::optional<axis_link> *linked)
{
    const auto &[label, range, mode] = axis;
    const auto &[fit, invert, bounds, span, ticks, numbers] = options;
    const bool shared = linked && linked->has_value();
    const int flags = axis_flags<spatial>(settings, grid, invert, automatic && !range && !shared);
    if constexpr (spatial)
    {
        ImPlot3D::SetupAxis(id, label.c_str(), flags);
    }
    else
    {
        ImPlot::SetupAxis(id, label.c_str(), flags);
    }
    setup_scale<spatial>(id, mode);
    setup_constraints<spatial>(id, options);
    if (shared)
    {
        setup_link(id, **linked);
    }
    else if (range)
    {
        setup_range<spatial>(id, *range);
    }
    setup_ticks<spatial>(id, options);
}
} // namespace

/// Configure each visible coordinate before submitting plot items.
void setup_axes(const figure &fig, linked_axes &links, const config &settings, bool manual, bool reset)
{
    const auto show_grid = settings.show_grid(fig.grid_visible());
    const std::array axes{&fig.xaxis(), &fig.yaxis(), &fig.zaxis()};
    constexpr std::array ids{ImAxis_X1, ImAxis_Y1};
    for (int i = 0; i < (fig.spatial() ? 3 : 2); ++i)
    {
        const auto &options = fig.options(i);
        const auto &[fit, invert, bounds, span, ticks, numbers] = options;
        const bool automatic = !fig.focus() && (reset || (!manual && fit.value_or(fig.auto_fit())));
        if (fig.spatial())
        {
            setup<true>(i, *axes[i], options, settings, show_grid, automatic, nullptr);
        }
        else
        {
            setup<false>(ids[i], *axes[i], options, settings, show_grid, automatic, &links[i]);
        }
    }
}
} // namespace plots::detail
