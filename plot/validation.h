/** @file
 * Domain checks shared by numerical datasets, figure builders and rendering options.
 * These predicates accept plain values so they can also run during constant evaluation.
 */
#pragma once

#include <cmath>
#include <concepts>
#include <span>
#include <string_view>

namespace plots::detail
{
    /** True for a usable logarithmic coordinate, radius or duration. */
    constexpr bool positive(std::floating_point auto value) noexcept
    {
        return value > 0 && std::isfinite(value);
    }

    /** True for a finite size, including a disabled zero-width margin. */
    constexpr bool nonnegative(std::floating_point auto value) noexcept
    {
        return value >= 0 && std::isfinite(value);
    }

    /** Opacity and normalized playback positions include both endpoints. */
    constexpr bool unit_interval(std::floating_point auto value) noexcept
    {
        return value >= 0 && value <= 1;
    }

    /** Require finite increasing endpoints and optionally a positive domain. */
    constexpr bool valid_range(double lo, double hi, bool log) noexcept
    {
        return lo < hi && std::isfinite(lo) && std::isfinite(hi) && (!log || lo > 0);
    }

    /** Preserve irregular spacing while rejecting ties, reversals and nonfinite samples. */
    constexpr bool increasing(std::span<const double> values) noexcept
    {
        for (std::size_t i = 0; i < values.size(); ++i)
            if (!std::isfinite(values[i]) || (i && values[i] <= values[i-1])) return false;
        return true;
    }

    /** An item label doubles as an ImGui ID. Embedded NUL and hidden suffixes change it. */
    constexpr bool valid_label(std::string_view label) noexcept
    {
        return !label.empty() && !label.contains("##") && !label.contains('\0');
    }
}
