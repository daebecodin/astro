/** @file
 * Project benchmark results onto physical time, elapsed wall time and cost axes.
 */
#pragma once

#include "measurements.h"
#include "benchmark/results.h"
#include <format>

namespace plots
{
    /** Standalone columns for one setting. Elapsed seconds belong only to accepted states. */
    class bench_series
    {
        series time_, elapsed_, energy_, error_, accepted_energy_, accepted_error_;
        series position_, velocity_, epochs_;
        std::string label_;

        /// Compute signed energy change divided by the magnitude of the initial energy.
        static series relative(const std::string& label, const auto& energies)
        {
            const auto initial = energies.front();
            if (astro::numeric::zero(initial)) return {};
            return detail::numeric_column(label, energies | std::views::transform([initial](auto e) {
                return (e - initial) / std::abs(initial);
            }));
        }

        public:
            /// Materialize one successful setting with separate physical and wall-time coordinates.
            template<class R>
            bench_series(const astro::bench_result<R>& result, std::string label)
                : label_(std::move(label))
            {
                const auto [accepted, sampled, wall] = result.energies();
                const auto labels = detail::labels(result.history());
                const auto& [length, mass, unit] = labels;
                const auto& [sample_times, sample_values] = sampled;
                const bool grid = !sample_times.empty();
                const auto& [times, energies] = grid ? sampled : accepted;
                const auto [position, velocity] = result.deviations();
                if (!position.empty())
                {
                    position_ = detail::numeric_column(label_, position, length);
                    velocity_ = detail::numeric_column(label_, velocity,
                        length.empty() || unit.empty() ? "" : length + "/" + unit);
                }
                const auto& [endpoints, values] = accepted;
                const auto energy_unit = detail::energy_unit(labels);
                epochs_ = detail::numeric_column("Simulated time", endpoints, unit);
                elapsed_ = detail::numeric_column("Elapsed runtime", wall, "s");
                time_ = detail::numeric_column("Time", times, unit);
                accepted_energy_ = detail::numeric_column(label_, values, energy_unit);
                accepted_error_ = relative(label_, values);
                energy_ = grid ? detail::numeric_column(label_, energies, energy_unit) : accepted_energy_;
                error_ = grid ? relative(label_, energies) : accepted_error_;
            }

            /// Return maximum body displacement from the reference at each shared epoch.
            const series& position_error() const { return position_; }
            /// Return maximum body velocity difference from the reference at each shared epoch.
            const series& velocity_error() const { return velocity_; }
            /// Return the physical epochs for sampled energies and reference differences.
            const series& time() const { return time_; }
            /// Return the simulated epochs corresponding to measured wall timestamps.
            const series& epochs() const { return epochs_; }
            /// Return cumulative profiling seconds at accepted states, starting at zero.
            const series& elapsed() const { return elapsed_; }
            /// Return accepted-state energies paired with elapsed wall seconds.
            const series& total_energy() const { return accepted_energy_; }
            /// Return energy on the physical sampling grid.
            const series& sampled_energy() const { return energy_; }
            /// Return signed relative energy changes on the physical sampling grid.
            const series& energy_error() const { return error_; }
            /// Return signed relative energy changes at measured wall timestamps.
            const series& elapsed_error() const { return accepted_error_; }
    };

    /** Own the projected benchmark series and construct independent comparison figures. */
    class comparison
    {
        std::vector<bench_series> runs_;
        std::vector<std::string> failures_;
        series runtime_, steps_, peak_, spread_;
        struct cost_point
        {
            std::string label;
            std::array<double, 3> seconds;
            double peak;
        };
        std::vector<cost_point> costs_;

        /// Project a quantity against accepted-step timestamps with an epoch tooltip.
        figure::builder<2> elapsed_plot(bool error) const;

        /// Use the same error limits for physical and elapsed-time traces.
        std::pair<double, double> error_range() const;

        public:
            /// Collect completed runs and retain failure details outside the cost ranking.
            template<class R>
            explicit comparison(const std::vector<astro::bench_result<R>>& results)
            {
                std::vector<double> runtime, steps, peaks, spread;
                std::string unit;
                std::size_t index{};
                for (const auto& row : results)
                {
                    const auto [name, dt, tol, failure] = row.settings();
                    const auto peak = row.energy_error();
                    auto label = std::format("{} {} dt={}", ++index, name, dt);
                    if (tol)
                    {
                        const auto& [relative, abs] = *tol;
                        label += std::format(" rtol={}", relative);
                        if (abs) label += std::format(" atol={}", *abs);
                    }
                    if (!row.complete())
                    {
                        failures_.push_back(label + " " + failure);
                        continue;
                    }
                    runs_.emplace_back(row, label);
                    unit = runs_.back().time().unit();
                    const double low = row.quantile(.25), median = row.runtime(), high = row.quantile(.75);
                    runtime.push_back(median);
                    spread.push_back(high - low);
                    steps.push_back(trajectory::detail::coordinate(dt));
                    peaks.push_back(peak ? trajectory::detail::coordinate(*peak)
                                         : std::numeric_limits<double>::quiet_NaN());
                    if (detail::positive(peaks.back()) && detail::positive(low))
                        costs_.push_back({label, {low, median, high}, peaks.back()});
                }
                runtime_ = series("Median runtime", runtime, "s");
                spread_ = series("Runtime IQR", spread, "s");
                steps_ = series("Initial step", steps, unit);
                peak_ = series("Peak relative energy error", peaks);
            }

            /// Display total energy against profiled elapsed seconds.
            [[nodiscard]] figure::builder<2> energy_vs_runtime() const;
            /// Display signed relative error against profiled elapsed seconds.
            [[nodiscard]] figure::builder<2> error_vs_runtime() const;
            /// Display signed relative error on each run's own simulation clock.
            [[nodiscard]] figure::builder<2> error_vs_time() const;
            /// Display median solve times, interquartile intervals and nondominated settings.
            [[nodiscard]] figure::builder<2> cost_vs_error() const;

            /// Iterate over completed settings in registration order.
            auto begin() const { return runs_.begin(); }
            /// Mark the end of completed settings.
            auto end() const { return runs_.end(); }
            /// Borrow labels and diagnostics for unsuccessful configurations.
            const auto& failures() const { return failures_; }
            /// Return median solve seconds in successful registration order.
            series runtime() const { return runtime_; }
            /// Return the interquartile runtime spread in seconds for each completed setting.
            series runtime_iqr() const { return spread_; }
            /// Return the configured initial step for each completed setting.
            series step_size() const { return steps_; }
            /// Return per-setting peak relative errors with gaps for undefined ratios.
            series peak_energy_error() const { return peak_; }

            /// Require a common physical clock across completed settings.
            series time() const
            {
                if (runs_.empty()) throw std::invalid_argument("No completed runs");
                const auto& first = runs_.front().time();
                for (const auto& run : runs_)
                    if (!std::ranges::equal(first.values(), run.time().values(),
                                            astro::detail::same_epoch<double>))
                        throw std::invalid_argument("Different sample clocks. Use per-run time or save_interval");
                return first;
            }

            /// Group signed relative energy changes on the verified shared clock.
            group energy_error() const
            {
                (void)time();
                std::vector<series> errors;
                for (const auto& run : runs_) errors.push_back(run.energy_error());
                return group("Signed relative energy error", std::move(errors));
            }
    };
}

#include "comparison.tpp"
