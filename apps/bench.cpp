/** @file
 * Compare solver accuracy and cost for a normalized circular binary.
 */
#include "astro.h"
#include "plot/adapters/benchmark.h"
#include "plot/render.h"

namespace
{
    using result = astro::bench_result<double>;

    /** A setting is dominated when another setting improves one metric without worsening the other. */
    bool dominated(const result& row, const std::vector<result>& results)
    {
        const auto cost = row.runtime();
        const auto error = row.energy_error().value();
        return std::ranges::any_of(results, [&](const auto& other) {
            if (!other.complete() || !other.energy_error()) return false;
            const auto runtime = other.runtime();
            const auto peak = *other.energy_error();
            return runtime <= cost && peak <= error && (runtime < cost || peak < error);
        });
    }

    /// Plot median runtime against peak error with horizontal interquartile intervals.
    auto costs(const std::vector<result>& results)
    {
        auto fig = plots::figure::xy();
        std::size_t index{}, unavailable{};
        double left = std::numeric_limits<double>::infinity(), right{}, bottom = left, top{};
        for (const auto& row : results)
        {
            const auto [method, dt, tol, failure] = row.settings();
            auto label = std::format("{} {} dt={}", ++index, method, dt);
            if (tol)
            {
                const auto& [relative, absolute] = *tol;
                label += std::format(" rtol={}", relative);
            }
            const auto peak = row.energy_error();
            if (!row.complete() || !peak || *peak <= 0 || row.quantile(.25) <= 0)
            {
                ++unavailable;
                std::cerr << label << " omitted from log axes. "
                          << (failure.empty() ? "Zero or undefined error or runtime" : failure) << '\n';
                continue;
            }
            const bool frontier = !dominated(row, results);

            const double x[]{row.quantile(.25), row.runtime(), row.quantile(.75)};
            const double y[]{*peak, *peak, *peak};
            left = std::min(left, x[0]);
            right = std::max(right, x[2]);
            bottom = std::min(bottom, *peak);
            top = std::max(top, *peak);
            const auto ink = plots::style().marker(frontier ? plots::marker::diamond : plots::marker::circle,
                                                  frontier ? 6 : 4).marker_offset(1).marker_every(3);
            fig.line(label, x, y, ink);
        }
        if (fig.lines().empty()) throw std::runtime_error("No positive cost and error pairs");
        fig.xlim(left * .85, right * 1.15).ylim(bottom * .5, top * 2).legend(false);
        fig.title(std::format("Median runtime and IQR   |   Diamonds mark the frontier   |   {} omitted", unavailable))
           .xlabel("Runtime (s)").ylabel("Peak relative energy error").logx().logy();
        return fig;
    }

    /// Assemble physical and elapsed-time traces alongside the cost comparison.
    auto comparison(const std::vector<result>& results)
    {
        const plots::benchmark data(results);
        auto energy = plots::figure::xy();
        auto signed_error = plots::figure::xy();
        auto physical = plots::figure::xy();
        auto cost = costs(results);
        double end{}, low{}, high{};
        for (const auto& run : data)
        {
            end = std::max(end, run.elapsed().values().back());
            for (const auto& series : {run.energy_error(), run.elapsed_error()})
            {
                const auto [lo, hi] = std::ranges::minmax(series.values());
                low = std::min(low, lo);
                high = std::max(high, hi);
            }
            const auto endpoint = plots::style().marker(plots::marker::circle, 4)
                .marker_offset(run.elapsed().size()-1);
            energy.line(run.elapsed(), run.total_energy(), endpoint).tooltip(run.epochs());
            signed_error.line(run.elapsed(), run.elapsed_error(), endpoint).tooltip(run.epochs());
            physical.line(run.time(), run.energy_error());
        }
        const auto initial = data.begin()->total_energy().front();
        const double pad = .08 * (high - low);
        signed_error.xlim(0, end*1.05).ylim(low-pad, high+pad).legend(false);
        physical.ylim(low-pad, high+pad).legend(false);
        energy.xlim(0, end*1.05).yformat(plots::format::fixed, 7)
              .ylim(initial + (low-pad)*std::abs(initial), initial + (high+pad)*std::abs(initial));
        energy.hline(initial, "Initial energy")
              .title("Total energy vs elapsed runtime").ylabel("Total energy");
        signed_error.title("Energy error vs elapsed runtime").ylabel("Signed relative error");
        physical.title("Energy error vs simulated time").ylabel("Signed relative error");
        return plots::matrix({{energy, signed_error}, {physical, cost}});
    }
}

/// Compare a binary sweep interactively or export the dashboard to a directory.
int main(int argc, char** argv)
try
{
    using namespace astro;
    using enum astro::integrator;
    auto binary = presets::binary();
    constexpr methods sweep{integrators{leapfrog, rk4, dopri54}, steps{.125, .0625},
                            tolerances{tolerance{1e-8, 1e-11}}};
    // Align the common grid with both fixed methods to avoid measuring interpolation artifacts.
    bench compare(make_system(binary), sweep, {.save_interval=.125});
    auto dashboard = comparison(compare.run(20));
    if (argc == 2) plots::save(std::move(dashboard), "benchmark.png", argv[1]);
    else if (argc == 1) plots::show(std::move(dashboard), {.overlay=true});
    else throw std::invalid_argument("Usage: astro_bench [output-directory]");
}
catch (const std::exception& error)
{
    std::cerr << error.what() << '\n';
    return 1;
}
