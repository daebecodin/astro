/** @file
 * Summarize cost and energy drift and compare sampled states against a reference.
 */
#pragma once

#include "core/analysis/system/conservation.h"
#include "methods.h"
#include "core/analysis/system/differences.h"
#include <algorithm>
#include <cmath>
#include <span>
#include <string>
#include <tuple>

namespace astro
{
/** A setting is dominated if another improves either metric without worsening the other. */
inline bool dominated(double cost, double error, std::span<const double> runtimes, std::span<const double> errors)
{
    if (runtimes.size() != errors.size())
    {
        throw std::invalid_argument("Unpaired benchmark metrics");
    }
    for (std::size_t i = 0; i < runtimes.size(); ++i)
    {
        if (runtimes[i] <= cost && errors[i] <= error && (runtimes[i] < cost || errors[i] < error))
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
        if (!complete() || trials.empty() || !(p >= 0 && p <= 1))
        {
            throw std::domain_error("Expected completed trials and a quantile in [0,1]");
        }
        auto sorted = trials;
        std::ranges::sort(sorted);
        const double index = p * (sorted.size() - 1);
        const auto i = static_cast<std::size_t>(index);
        return std::lerp(sorted[i], sorted[std::min(i + 1, sorted.size() - 1)], index - i);
    }
    /// Return the median duration of completed timed solves in seconds.
    [[nodiscard]] double runtime() const
    {
        return quantile(.5);
    }
    /// Return the difference between the 75th and 25th runtime percentiles in seconds.
    [[nodiscard]] double iqr() const
    {
        return quantile(.75) - quantile(.25);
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
        long double sum{};
        for (R energy : energies)
        {
            const R change = energy - initial;
            if (!std::isfinite(change))
            {
                throw std::domain_error("Nonfinite energy change");
            }
            absolute_peak = std::max(absolute_peak, std::abs(change));
            sum += static_cast<long double>(change) * change;
        }
        if (!numeric::zero(initial))
        {
            peak = absolute_peak / std::abs(initial);
            final_error = (energies.back() - initial) / std::abs(initial);
            rms = std::sqrt(sum / energies.size()) / std::abs(initial);
        }
    }
};
} // namespace astro
