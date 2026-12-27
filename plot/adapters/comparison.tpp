/** @file
 * Build editable figures from independent physical, profiling and trial clocks.
 */
#pragma once

namespace plots
{
/// Include zero and pad both ends of the joint range by eight percent.
inline std::pair<double, double> comparison<void>::error_range() const
{
    double low{}, high{};
    for (const auto &run : runs_)
    {
        for (const auto *errors : {&run.energy_error(), &run.elapsed_error()})
        {
            for (double value : errors->values())
            {
                low = std::min(low, value);
                high = std::max(high, value);
            }
        }
    }
    const double pad = .08 * (high - low);
    return {low - pad, high + pad};
}

/// Keep accepted energies and wall timestamps paired even with a resampled physical clock.
inline figure::builder<2> comparison<void>::elapsed_plot(bool error) const
{
    auto fig = figure::xy();
    double end{};
    for (const auto &run : runs_)
    {
        const auto &values = error ? run.elapsed_error() : run.total_energy();
        if (values.empty())
        {
            continue;
        }
        const auto &clock = run.elapsed();
        end = std::max(end, clock.values().back());
        const auto ink = style().marker(marker::circle, 4).marker_offset(clock.size() - 1);
        fig.line(clock, values, ink).tooltip(run.epochs());
    }
    if (fig.lines().empty())
    {
        throw std::domain_error("No usable elapsed-time traces");
    }
    if (end > 0)
    {
        fig.xlim(0, end * 1.05);
    }
    return fig;
}

/// Mark the initial energy and map the common relative range back to energy units.
inline figure::builder<2> comparison<void>::energy_vs_runtime() const
{
    auto fig = elapsed_plot(false);
    const double initial = runs_.front().total_energy().front();
    const auto [low, high] = error_range();
    const double bottom = initial + low * std::abs(initial), top = initial + high * std::abs(initial);
    if (bottom < top)
    {
        fig.ylim(bottom, top);
    }
    fig.hline(initial, "Initial energy")
       .yformat(format::fixed, 7)
       .title("Total energy vs elapsed runtime")
       .ylabel("Total energy");
    return fig;
}

/// Display the accepted-state errors against elapsed wall seconds.
inline figure::builder<2> comparison<void>::error_vs_runtime() const
{
    auto fig = elapsed_plot(true);
    const auto [low, high] = error_range();
    if (low < high)
    {
        fig.ylim(low, high);
    }
    fig.legend(false).title("Energy error vs elapsed runtime").ylabel("Signed relative error");
    return fig;
}

/// Use each setting's physical epochs, including irregular adaptive samples.
inline figure::builder<2> comparison<void>::error_vs_time() const
{
    auto fig = figure::xy();
    for (const auto &run : runs_)
    {
        if (!run.energy_error().empty())
        {
            fig.line(run.time(), run.energy_error());
        }
    }
    if (fig.lines().empty())
    {
        throw std::domain_error("No defined relative energy errors");
    }
    const auto [low, high] = error_range();
    if (low < high)
    {
        fig.ylim(low, high);
    }
    fig.legend(false).title("Energy error vs simulated time").ylabel("Signed relative error");
    return fig;
}

/// Plot the middle half of solve times with a marker at the median.
inline figure::builder<2> comparison<void>::cost_vs_error() const
{
    if (costs_.empty())
    {
        throw std::domain_error("No positive cost and error pairs");
    }
    auto fig = figure::xy();
    double left = std::numeric_limits<double>::infinity(), right{}, bottom = left, top{};
    for (const auto &[label, seconds, peak] : costs_)
    {
        const auto &[lower, median, upper] = seconds;
        left = std::min(left, lower);
        right = std::max(right, upper);
        bottom = std::min(bottom, peak);
        top = std::max(top, peak);
        const double errors[]{peak, peak, peak};
        const bool frontier = !astro::dominated(median, peak, runtime_.values(), peak_.values());
        const auto ink = style()
                             .marker(frontier ? marker::diamond : marker::circle, frontier ? 6 : 4)
                             .marker_offset(1)
                             .marker_every(3);
        fig.line(label, seconds, errors, ink);
    }
    const auto omitted = runs_.size() + failures_.size() - costs_.size();
    fig.xlim(left * .85, right * 1.15).ylim(bottom * .5, top * 2).legend(false);
    fig.title(std::format("Median runtime and IQR   |   Diamonds mark the frontier   |   {} omitted", omitted))
       .xlabel("Runtime (s)")
       .ylabel("Peak relative energy error")
       .logx()
       .logy();
    return fig;
}
} // namespace plots
