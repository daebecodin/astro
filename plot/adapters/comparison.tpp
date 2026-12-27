/** @file
 * Build editable figures from independent physical, profiling and trial clocks.
 */
#pragma once

namespace plots
{
namespace detail
{
/** Margins and emphasis shared by the benchmark comparison figures. */
struct comparison_layout
{
    /** Empty space at both ends of the signed error axis, as a fraction of its range. */
    static constexpr double error_padding = .08;
    /** The elapsed axis ends this factor beyond the slowest run. */
    static constexpr double runtime_end = 1.05;

    /*
     * The cost figure has logarithmic axes, so its margins are factors of the data bounds.
     * Errors usually span more decades than runtimes and get the wider margin.
     */
    static constexpr double cost_left = .85, cost_right = 1.15;
    static constexpr double cost_bottom = .5, cost_top = 2;

    /** Marker radii in pixels. Settings on the cost frontier stand out. */
    static constexpr float marker = style_defaults::marker_size;
    static constexpr float frontier_marker = 6;

    /** Energy drift appears only in the last digits, so the energy axis shows more of them. */
    static constexpr int energy_digits = 7;
};
/** Undo a signed relative change, value = initial + change · |initial|. */
inline double restore_change(double change, double initial)
{
    return initial + change * std::abs(initial);
}
} // namespace detail

/// Include zero and pad both ends of the joint range by the same fraction.
inline std::pair<double, double> comparison<void>::error_range() const
{
    limits range{0, 0};
    for (const auto &run : runs_)
    {
        for (const auto *errors : {&run.energy_error(), &run.elapsed_error()})
        {
            for (double value : errors->values())
            {
                detail::extend(range, value);
            }
        }
    }
    const auto [low, high] = range;
    const double pad = detail::comparison_layout::error_padding * (high - low);
    return {low - pad, high + pad};
}

/// Keep accepted energies and wall timestamps paired even with a resampled physical clock.
inline figure::builder<2> comparison<void>::elapsed_plot(bool error) const
{
    using layout = detail::comparison_layout;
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
        const auto ink = style().marker(marker::circle, layout::marker).marker_offset(clock.size() - 1);
        fig.line(clock, values, ink).tooltip(run.epochs());
    }
    if (fig.lines().empty())
    {
        throw std::domain_error("No usable elapsed-time traces");
    }
    if (end > 0)
    {
        fig.xlim(0, end * layout::runtime_end);
    }
    return fig;
}

/// Mark the initial energy and map the common relative range back to energy units.
inline figure::builder<2> comparison<void>::energy_vs_runtime() const
{
    auto fig = elapsed_plot(false);
    const double initial = runs_.front().total_energy().front();
    const auto [low, high] = error_range();
    const double bottom = detail::restore_change(low, initial), top = detail::restore_change(high, initial);
    if (bottom < top)
    {
        fig.ylim(bottom, top);
    }
    fig.hline(initial, "Initial energy")
       .yformat(format::fixed, detail::comparison_layout::energy_digits)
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
    using layout = detail::comparison_layout;
    auto fig = figure::xy();
    limits runtimes = detail::empty_range, peaks = detail::empty_range;
    for (const auto &[label, seconds, peak] : costs_)
    {
        const auto &[lower, median, upper] = seconds;
        detail::extend(runtimes, {lower, upper});
        detail::extend(peaks, peak);
        const double errors[]{peak, peak, peak};
        const bool frontier = !astro::dominated(median, peak, runtime_.values(), peak_.values());
        const auto ink = style()
                             .marker(frontier ? marker::diamond : marker::circle,
                                     frontier ? layout::frontier_marker : layout::marker)
                             .marker_offset(1) /* The median sits between the two quartiles. */
                             .marker_every(seconds.size());
        fig.line(label, seconds, errors, ink);
    }
    const auto omitted = runs_.size() + failures_.size() - costs_.size();
    const auto [left, right] = runtimes;
    const auto [bottom, top] = peaks;
    fig.xlim(left * layout::cost_left, right * layout::cost_right)
       .ylim(bottom * layout::cost_bottom, top * layout::cost_top)
       .legend(false);
    fig.title(std::format("Median runtime and IQR   |   Diamonds mark the frontier   |   {} omitted", omitted))
       .xlabel("Runtime (s)")
       .ylabel("Peak relative energy error")
       .logx()
       .logy();
    return fig;
}
} // namespace plots
