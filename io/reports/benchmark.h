/** @file
 * Print measured runtime and energy drift outside timed solver trials.
 */
#pragma once

#include "../format.h"
#include "benchmark/results.h"

namespace io
{
namespace detail
{
/// Print the requested tolerances. Rows that use the solver's defaults show nothing.
inline void requested_tolerance(const std::optional<astro::tolerance> &requested, const format &fmt)
{
    if (!requested)
    {
        return;
    }
    const auto &[relative, absolute] = *requested;
    auto &out = fmt.stream();
    std::print(out, " rtol={}", fmt.number(relative));
    if (absolute)
    {
        std::print(out, " atol={}", fmt.number(*absolute));
    }
}

/// Keep failed settings visible and distinguish undefined errors from exact zeros.
inline void benchmark_row(const auto &result, const format &fmt)
{
    const auto [method, step, tolerance, failure] = result.settings();
    auto &out = fmt.stream();
    std::print(out, "{:<18} {:>12} ", method, fmt.number(step));
    if (result.complete())
    {
        /* The relative error is empty when the initial energy is zero. */
        const auto peak = result.energy_error().transform([&](auto error) { return fmt.number(error); });
        std::print(out, "{:>16} {:>16}", fmt.number(result.runtime()), peak.value_or("undefined"));
    }
    else
    {
        std::print(out, "Failed: {}", failure);
    }
    requested_tolerance(tolerance, fmt);
    std::println(out, "");
}
} // namespace detail

/// Report a benchmark sweep in registration order.
template <class R> void print(std::span<const astro::bench_result<R>> results, format fmt = {})
{
    std::println(fmt.stream(), "{:<18} {:>12} {:>16} {:>16}", "Method", "Initial step", "Median (s)", "Peak |dE/E0|");
    for (const auto &result : results)
    {
        detail::benchmark_row(result, fmt);
    }
}

/// Borrow the result vector without copying recorded histories.
template <class R> void print(const std::vector<astro::bench_result<R>> &results, format fmt = {})
{
    print(std::span(results), fmt);
}

/// Report one configuration with the same headings as the full sweep.
template <class R> void print(const astro::bench_result<R> &result, format fmt = {})
{
    print(std::span(&result, 1), fmt);
}
} // namespace io
