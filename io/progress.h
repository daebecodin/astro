/** @file
 * Limit terminal refreshes by wall time independently of the accepted step rate.
 */
#pragma once

#include "reports/simulation.h"
#include <chrono>
#include <algorithm>

namespace io::detail
{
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
        auto &[started_at, last_update, first, end, display, shown] = *this;
        const auto now = clock::now();
        if (now - last_update < refresh)
        {
            return;
        }
        last_update = now;
        const auto fraction = std::clamp((time - first) / (end - first), 0.L, 1.L);
        auto &out = fmt.stream();
        const auto &[factor, unit] = display;
        std::print(out, "\rCurrent time        {} {}   {:6.2f}%    ", fmt.number(time * factor), unit, 100 * fraction);
        out.flush();
        shown = true;
    }
};
} // namespace io::detail
