/** @file
 * Clip and parameterize preset stroke patterns in projected pixel coordinates.
 */
#include "stroke.h"
#include "colors.h"
#include "drawing.h"

namespace plots::detail
{
    namespace
    {
        /// Read the active transform for one coordinate.
        scale axis_scale(const axis& settings)
        {
            const auto& [label, range, scaling] = settings;
            return scaling;
        }

        /// Dispatch coordinate buffers to the native line primitive for this dimension.
        template<class Spec>
        void submit(const drawing& item, const double* x, const double* y, const double* z, int count, Spec spec)
        {
            if constexpr (std::same_as<Spec, ImPlot3DSpec>)
                ImPlot3D::PlotLine(item.name(), x, y, z, count, spec);
            else
                ImPlot::PlotLine(item.name(), x, y, count, spec);
        }

        /// Fit the original samples and submit visible strokes in bounded batches.
        template<class Spec>
        void render(const drawing& item, batch& scratch)
        {
            constexpr bool spatial = std::same_as<Spec, ImPlot3DSpec>;
            const auto& [fig, index, count, colors, rect, clip] = item;
            const auto& [kind, appearance, mapped] = item.settings();
            const auto [x, y, z] = item.coordinates();
            const auto preset = kind == primitive::scatter ? pattern::none
                : appearance.pattern().value_or(pattern::solid);
            auto spec = specification<Spec>(appearance, colors, false, index);
            if (preset == pattern::solid)
            {
                submit(item, x.data(), y.data(), z.data(), count, spec);
                return;
            }

            // Fit original data even when an extremum falls in a gap or between markers.
            auto fit = spec;
            fit.LineWeight = 0;
            submit(item, x.data(), y.data(), z.data(), count, fit);
            if (preset == pattern::none || count < 2) return;

            const auto& [origin, size] = rect;
            const auto [left, top] = origin;
            const auto [width, height] = size;
            const auto pad = spec.LineWeight;
            const auto x_scale = axis_scale(fig.xaxis()), y_scale = axis_scale(fig.yaxis());
            const auto z_scale = axis_scale(fig.zaxis());
            if constexpr (spatial) spec.Flags = ImPlot3DLineFlags_Segments | ImPlot3DLineFlags_NoFit;
            else spec.Flags = int(ImPlotLineFlags_Segments) | int(ImPlotItemFlags_NoFit);

            scratch.clear();
            auto& [xs, ys, zs, ink, fills, edges, sizes] = scratch;
            const auto flush = [&] {
                if (xs.empty()) return;
                spec.LineColors = colors ? ink.data() : nullptr;
                submit(item, xs.data(), ys.data(), zs.data(), static_cast<int>(xs.size()), spec);
                scratch.clear();
            };
            const auto project = [&](int i) {
                return spatial ? ImPlot3D::PlotToPixels(x[i], y[i], z[i]) : ImPlot::PlotToPixels(x[i], y[i]);
            };

            stroke path(preset);
            auto previous = project(0);
            for (int i = 1; i < count; ++i)
            {
                const auto [ax, ay] = previous;
                previous = project(i);
                const auto [bx, by] = previous;
                const double distance = std::hypot(double(bx) - ax, double(by) - ay);
                if (!std::isfinite(distance)) { path.reset(); continue; }
                double first = 0, last = 1;
                const bool visible = clip_axis(ax, bx, left - pad, left + width + pad, first, last)
                    && clip_axis(ay, by, top - pad, top + height + pad, first, last);
                path.edge(distance, visible ? first : 0, visible ? last : 0, [&](double begin, double end) {
                    for (double t : {begin, end})
                    {
                        xs.push_back(interpolate(x[i-1], x[i], t, x_scale));
                        ys.push_back(interpolate(y[i-1], y[i], t, y_scale));
                        if constexpr (spatial) zs.push_back(interpolate(z[i-1], z[i], t, z_scale));
                    }
                    // ImPlot indexes the first vertex. ImPlot3D indexes the segment.
                    if (colors) ink.insert(ink.end(), spatial ? 1 : 2, colors[i-1]);
                    if (xs.size() >= 8192) flush();
                });
            }
            flush();
        }
    }

    /// Submit the line using its preset pattern and the visible sample prefix.
    void draw_stroke(const drawing& item, batch& scratch)
    {
        const auto& [fig, index, count, colors, rect, clip] = item;
        if (fig.spatial()) render<ImPlot3DSpec>(item, scratch);
        else render<ImPlotSpec>(item, scratch);
    }
}
