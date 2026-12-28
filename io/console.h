/** @file
 * Observe one simulation run without retaining the simulation or changing its samples.
 */
#pragma once

#include "io/namespaces.h"
#include "math/throw_if.h"
#include "progress.h"
#include "reports/simulation.h"

namespace io
{
/** An aggregate so default and named configuration use the same syntax. */
struct console
{
    bool initial = true;
    bool progress = true;
    bool summary = true;
    int precision = default_precision;
    std::chrono::milliseconds refresh{100};
    std::optional<units::time> time{};
    std::ostream *output = &std::cout;
    detail::progress_state state{};

    /**
     * Validate the destination and print the settings before the first integration step.
     *
     * The run passes its resolved endpoint policy, which selects the rounding of the step
     * estimate. The argument is optional so existing direct calls still compile. Without it
     * the estimate assumes the exact target, like sim.run().
     */
    void begin(const auto &run, auto target, std::optional<ode::endpoint> endpoint = {})
    {
        const format fmt{.precision = precision, .output = output};
        fmt.stream();
        astro::throw_if(refresh.count() < 0, "Negative progress refresh interval");
        const auto clock = detail::display_clock(run, time);
        if (initial)
        {
            detail::settings(fmt, run, target, clock, endpoint);
        }
        const auto &[config, start, end, counts, frames, interrupted] = run;
        const auto now = std::chrono::steady_clock::now();
        state = {now, now, start, target, clock};
    }

    /// Update only after an accepted step and successful sample.
    void update(auto time)
    {
        if (progress)
        {
            state.update(time, refresh, {.precision = precision, .output = output});
        }
    }

    /// Publish measured elapsed seconds separately from simulated time.
    void end(const auto &run)
    {
        const auto &[started, last, start, target, clock, visible] = state;
        if (!output || started == std::chrono::steady_clock::time_point{})
        {
            return;
        }
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
        if (visible)
        {
            std::println(*output, "");
        }
        if (summary)
        {
            detail::summary({.precision = precision, .output = output}, run, clock);
            std::println(*output, "Runtime             {:.6f} s", elapsed.count());
        }
    }
};
} // namespace io
