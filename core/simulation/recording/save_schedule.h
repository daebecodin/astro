/** @file
 * Choose when a recording saves a frame: by step count, by time interval or at listed times.
 */
#pragma once

#include "core/overloaded.h"
#include "math/numeric/numerical.h"
#include "math/throw_if.h"
#include "units/quantity/quantity_input.h"

#include <algorithm>
#include <cstddef>
#include <variant>
#include <vector>

namespace astro::nbody
{
/** Save after every `count` accepted steps. The default saves every step. */
struct every_steps
{
    std::size_t count = 1;

    bool operator==(const every_steps &) const = default;
};

/**
 * Save at a fixed time interval, counted from the start of the recording:
 *
 *     .save = every(days(10))    physical time
 *     .save = every(0.05)        simulation time units
 *
 * Times inside a step are interpolated, so the solver's own steps do not change.
 */
struct every
{
    time_input interval;

    bool operator==(const every &) const = default;
};

/**
 * Save at the listed times. They are absolute simulation times in increasing order, and each
 * one can have its own unit:
 *
 *     .save = at_times({hours(6), days(10), years(2)})
 *     .save = at_times({values.begin(), values.end()})    from a list of plain numbers
 */
struct at_times
{
    std::vector<time_input> times;

    bool operator==(const at_times &) const = default;
};

/** Exactly one choice is active, so two of them can never conflict. */
using save_schedule = std::variant<every_steps, every, at_times>;

namespace detail
{
/** Reject an empty choice. The sampler checks the order of the times after converting them. */
inline void check_schedule(const save_schedule &save)
{
    const auto check_steps = [](const every_steps &steps) {
        throw_if(steps.count == 0, "every_steps() needs a positive number of steps");
    };
    const auto check_interval = [](const every &spacing) {
        throw_if(!numeric::positive_finite(spacing.interval.value), "every() needs a positive, finite interval");
    };
    const auto check_list = [](const at_times &list) {
        throw_if(list.times.empty(), "at_times() needs at least one time");
    };
    std::visit(astro::detail::overloaded{check_steps, check_interval, check_list}, save);
}

/** Times with a unit can be converted only once the system and its scales are known. */
[[nodiscard]] inline bool needs_scales(const save_schedule &save)
{
    constexpr auto physical = [](const time_input &time) { return time.physical; };
    return std::visit(
        astro::detail::overloaded{
            [](const every_steps &) { return false; },
            [&](const every &spacing) { return physical(spacing.interval); },
            [&](const at_times &list) { return std::ranges::any_of(list.times, physical); }
        },
        save
    );
}

/** Steps between frames. Schedules based on time look at every step. */
[[nodiscard]] inline std::size_t step_interval(const save_schedule &save) noexcept
{
    const auto *steps = std::get_if<every_steps>(&save);
    return steps ? steps->count : every_steps{}.count;
}
} // namespace detail
} // namespace astro::nbody
