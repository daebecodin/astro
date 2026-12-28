/** @file
 * Limit terminal refreshes by wall time independently of the accepted step rate.
 */
#pragma once

#include "reports/simulation.h"
#include <chrono>
#include <algorithm>

namespace io::detail
{
/** Completed part of an interval, between zero and one. */
inline long double completed_fraction(long double time, long double start, long double end)
{
    return std::clamp((time - start) / (end - start), 0.L, 1.L);
}

struct progress_state
{
    using clock = std::chrono::steady_clock;
    clock::time_point started{}, last{};
    long double start{}, target{};
    clock_units units;
    bool visible{};

    /// Overwrite the progress line only when the selected refresh interval has elapsed.
    void update(long double time, std::chrono::milliseconds refresh, const format &fmt)
    {
        const auto now = clock::now();
        if (now - last < refresh)
        {
            return;
        }
        last = now;
        const auto fraction = completed_fraction(time, start, target);
        auto &out = fmt.stream();
        const auto &[factor, unit] = units;
        std::print(out, "\rCurrent time        {} {}   {:6.2f}%    ", fmt.number(time * factor), unit, 100 * fraction);
        out.flush();
        visible = true;
    }
};
} // namespace io::detail
