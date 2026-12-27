/** @file
 * Normalize finite scalar samples and expand constant ranges for display.
 */
#pragma once

#include "../config/axis.h"

#include <memory>

namespace plots::detail
{
    /** A group can share one scalar field, including its precomputed extrema. */
    struct mapping
    {
        series field;
        limits bounds;

        /// Validate a scalar field and cache its minimum and maximum once.
        static std::shared_ptr<const mapping> make(series field)
        {
            const auto values = field.values();
            if (values.empty() || !std::ranges::all_of(values, [](double v) { return std::isfinite(v); }))
                throw std::invalid_argument("Color samples must be finite and nonempty");
            const auto [lo, hi] = std::ranges::minmax(values);
            return std::make_shared<const mapping>(std::move(field), limits{lo, hi});
        }
    };

    /** Avoid overflow when limits span both ends of the floating-point range. */
    inline float normalize(double value, limits range)
    {
        const auto [lo, hi] = range;
        if (value <= lo) return 0;
        if (value >= hi) return 1;
        const double factor = std::isfinite(hi - lo) ? 1 : .5;
        return static_cast<float>((value * factor - lo * factor) / (hi * factor - lo * factor));
    }

    /// Give a constant axis finite extent while preserving its scale domain.
    inline limits expand_constant(double value, bool logarithmic = false)
    {
        if (logarithmic)
        {
            const auto lo = value / 2, hi = value * 2;
            return {lo > 0 ? lo : value, std::isfinite(hi) ? hi : value};
        }
        const auto margin = std::max(1., std::abs(value)) * .01;
        const auto lo = value - margin, hi = value + margin;
        return {std::isfinite(lo) ? lo : value, std::isfinite(hi) ? hi : value};
    }
}
