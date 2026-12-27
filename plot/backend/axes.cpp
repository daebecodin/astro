/** @file
 * Translate common axis settings into ImPlot and ImPlot3D setup calls.
 */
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

/// Resolve decorations, transforms, limits and navigation for a single axis.
template <bool spatial>
void setup(int id, const axis &axis, const axis_options &options, const config &settings, bool grid, bool automatic,
           std::optional<axis_link> *linked)
{
    const auto &[label, range, mode] = axis;
    const auto &[fit, invert, bounds, span, ticks, numbers] = options;
    const auto [labels, marks, values, canvas] = settings.decorations();
    const bool linked_axis = linked && linked->has_value();
    const bool auto_fit = automatic && !range && !linked_axis;
    int flags = 0;
    if (!grid)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_NoGridLines) : int(ImPlotAxisFlags_NoGridLines);
    }
    if (!labels || canvas)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_NoLabel) : int(ImPlotAxisFlags_NoLabel);
    }
    if (!marks || canvas)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_NoTickMarks) : int(ImPlotAxisFlags_NoTickMarks);
    }
    if (!values || canvas)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_NoTickLabels) : int(ImPlotAxisFlags_NoTickLabels);
    }
    if (invert)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_Invert) : int(ImPlotAxisFlags_Invert);
    }
    if (auto_fit)
    {
        flags |= spatial ? int(ImPlot3DAxisFlags_AutoFit) : int(ImPlotAxisFlags_AutoFit);
    }
    if constexpr (spatial)
    {
        ImPlot3D::SetupAxis(id, label.c_str(), flags);
    }
    else
    {
        ImPlot::SetupAxis(id, label.c_str(), flags);
    }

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
    if (linked_axis)
    {
        auto &[extent, locked] = **linked;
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
    else if (range)
    {
        const auto &[lo, hi] = *range;
        if constexpr (spatial)
        {
            ImPlot3D::SetupAxisLimits(id, lo, hi, ImPlot3DCond_Always);
        }
        else
        {
            ImPlot::SetupAxisLimits(id, lo, hi, ImPlotCond_Always);
        }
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
