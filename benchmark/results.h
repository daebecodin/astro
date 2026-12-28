/** @file
 * Summarize cost and energy drift and compare sampled states against a reference.
 */
#pragma once

#include "core/analysis/system/conservation.h"
#include "methods.h"
#include "core/analysis/system/differences.h"
#include "math/statistics/distribution.h"
#include "math/throw_if.h"
#include <algorithm>
#include <cmath>
#include <ranges>
#include <span>
#include <string>
#include <tuple>

namespace astro
{
namespace detail
{
/** Largest and root-mean-square distance of a series from its first value. */
template <math::floating_point R> struct change_summary
{
    R largest{};
    long double rms{}; /**< √(Σ (xᵢ − x₀)² / N), kept wide until the caller scales it. */
};

/** Summarize a nonempty series. Throws std::domain_error if any difference is not finite. */
template <math::floating_point R> change_summary<R> changes_from_first(std::span<const R> values)
{
    change_summary<R> result;
    long double sum{};
    for (R value : values)
    {
        const R change = value - values.front();
        throw_if<std::domain_error>(!std::isfinite(change), "Nonfinite energy change");
        result.largest = std::max(result.largest, std::abs(change));
        sum += static_cast<long double>(change) * change;
    }
    result.rms = std::sqrt(sum / values.size());
    return result;
}
} // namespace detail

/** A setting is dominated if another improves either metric without worsening the other. */
inline bool dominated(double cost, double error, std::span<const double> runtimes, std::span<const double> errors)
{
    throw_if(runtimes.size() != errors.size(), "Unpaired benchmark metrics");
    for (const auto &[other_cost, other_error] : std::views::zip(runtimes, errors))
    {
        const bool no_worse = other_cost <= cost && other_error <= error;
        const bool better = other_cost < cost || other_error < error;
        if (no_worse && better)
        {
            return true;
        }
    }
    return false;
}

template <math::floating_point R> struct bench_result
{
    std::string method;
    R step{};
    std::optional<tolerance> requested;
    std::vector<double> trials, elapsed;
    std::optional<nbody::trajectory<R>> trace, sampled;
    std::string failure;
    std::optional<R> peak, final_error, rms;
    R absolute_peak{};
    analysis::time_series<R> accepted_energy, sampled_energy;

    std::shared_ptr<const bench_result> reference;
    std::vector<R> position_error, velocity_error;

    /// Borrow the measured trials and failure message for one configuration.
    auto status()
    {
        return std::tie(trials, failure);
    }
    /// Borrow accepted states, the optional physical grid and the wall-time trace.
    auto recordings()
    {
        return std::tie(trace, sampled, elapsed);
    }
    /// Append the elapsed seconds of one completed integration.
    void add_trial(double elapsed_seconds)
    {
        trials.push_back(elapsed_seconds);
    }
    /// Borrow the method, step, tolerance request and failure reason.
    auto settings() const
    {
        return std::tie(method, step, requested, failure);
    }
    /// Borrow the accepted and resampled energy histories with measured wall timestamps.
    auto energies() const
    {
        return std::tie(accepted_energy, sampled_energy, elapsed);
    }
    /// Borrow maximum position and velocity differences on the reference grid.
    auto deviations() const
    {
        return std::tie(position_error, velocity_error);
    }
    /// Check that the profiled run finished without a recorded failure.
    [[nodiscard]] bool complete() const
    {
        return failure.empty() && trace.has_value();
    }
    /// Return the integrator name reported by the solver.
    [[nodiscard]] const auto &name() const
    {
        return method;
    }
    /// Prefer the common physical grid when available and reject incomplete runs.
    [[nodiscard]] const auto &history() const
    {
        if (!complete())
        {
            throw std::logic_error("Incomplete benchmark: " + failure);
        }
        return sampled ? *sampled : *trace;
    }

    /// Interpolate sorted trial seconds at rank p times the number of gaps between trials.
    [[nodiscard]] double quantile(double p) const
    {
        throw_if<std::domain_error>(!complete() || trials.empty() || !(p >= 0 && p <= 1),
                                    "Expected completed trials and a quantile in [0,1]");
        return math::stats::quantile(std::span<const double>(trials), p);
    }
    /// Return the median duration of completed timed solves in seconds.
    [[nodiscard]] double runtime() const
    {
        return quantile(math::stats::quartile<double>::median);
    }
    /// Return the difference between the 75th and 25th runtime percentiles in seconds.
    [[nodiscard]] double iqr() const
    {
        using quartile = math::stats::quartile<double>;
        return quantile(quartile::upper) - quantile(quartile::lower);
    }
    /// Return the peak absolute relative energy change when the baseline is nonzero.
    [[nodiscard]] auto energy_error() const
    {
        return peak;
    }

    /** Maximum body-wise Euclidean difference on the common physical grid. */
    void compare(std::shared_ptr<const bench_result> baseline)
    {
        auto [positions, velocities] = analysis::differences(history(), baseline->history());
        position_error = std::move(positions);
        velocity_error = std::move(velocities);
        reference = std::move(baseline);
    }

    /** Compute peak, final signed and RMS changes relative to the magnitude of the initial energy. */
    void summarize()
    {
        accepted_energy = analysis::total_energy(*trace);
        if (sampled)
        {
            sampled_energy = analysis::total_energy(*sampled);
        }
        const auto &[times, energies] = sampled ? sampled_energy : accepted_energy;
        const R initial = energies.front();
        const auto [largest, rms_change] = detail::changes_from_first(std::span<const R>(energies));
        absolute_peak = largest;
        /* All three stay empty when the initial energy is zero. */
        final_error = analysis::relative_change(energies.back(), initial);
        if (final_error)
        {
            peak = absolute_peak / std::abs(initial);
            rms = rms_change / std::abs(initial);
        }
    }
};
} // namespace astro
