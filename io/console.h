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
    std::optional<units::time> time{}; /**< Unit of the printed times. Empty uses the one of the run. */
    std::chrono::milliseconds refresh{100};
    io::format format{}; /**< The same number style and destination that print() takes. */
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
        format.stream();
        astro::throw_if(refresh.count() < 0, "Negative progress refresh interval");
        const auto clock = detail::display_clock(run, time);
        if (initial)
        {
            detail::settings(format, run, target, clock, endpoint);
        }
        const auto now = std::chrono::steady_clock::now();
        state = {now, now, run.start_time, target, clock};
    }

    /// Update only after an accepted step and successful sample.
    void update(auto current)
    {
        if (progress)
        {
            state.update(current, refresh, format);
        }
    }

    /// Publish measured elapsed seconds separately from simulated time.
    void end(const auto &run)
    {
        if (!format.output || state.started == std::chrono::steady_clock::time_point{})
        {
            return;
        }
        const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - state.started;
        if (state.visible)
        {
            std::println(*format.output, "");
        }
        if (summary)
        {
            detail::summary(format, run, state.units);
            std::println(*format.output, "Runtime             {:.6f} s", elapsed.count());
        }
    }
};
} // namespace io
