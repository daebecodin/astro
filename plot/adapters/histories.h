/** @file
 * Compare borrowed simulations on their native recording grids. Figures own their samples.
 */
#pragma once

#include "measurements.h"
#include "core/analysis/system/differences.h"
#include <format>
#include <ranges>

namespace plots
{
/** Keep recorded trajectories alive and unchanged until all desired figures have been built. */
template <class R = double> class comparison
{
    using history = astro::nbody::trajectory<R>;
    struct entry
    {
        std::string label;
        const history *source;
        measurements<R> data;
    };
    std::vector<entry> runs_;
    const history *reference_{};

    /// Compare physical scale factors as well as labels, which may both say L0 or T0.
    void check_units(const history &source) const
    {
        if (runs_.empty())
        {
            return;
        }
        const auto &[name, first, data] = runs_.front();
        if (detail::labels(*first) != detail::labels(source) ||
            first->has_physical_units() != source.has_physical_units() ||
            (source.has_physical_units() && first->units() != source.units()))
        {
            throw std::invalid_argument("Compare recordings with the same unit system");
        }
    }

    /// Append all bodies from each run with run-qualified labels.
    template <std::size_t... Axes> auto projection(auto fig) const
    {
        if (runs_.empty())
        {
            throw std::invalid_argument("Add a trajectory before comparing");
        }
        const auto &[first_label, first, first_data] = runs_.front();
        bool shared_clock = true;
        for (const auto &[label, source, data] : runs_)
        {
            fig = trajectory::detail::project<nullptr, Axes...>(*source, std::move(fig), label + " / ");
            if (source == first)
            {
                continue;
            }
            shared_clock = shared_clock && source->frame_count() == first->frame_count();
            for (std::size_t i = 0; shared_clock && i < first->frame_count(); ++i)
            {
                shared_clock = astro::analysis::same_epoch(first->time(i), source->time(i));
            }
        }
        if (!shared_clock)
        {
            fig.timeline({});
        }
        return fig;
    }

    /// Keep independent physical clocks. No interpolation or shared sampling grid is assumed.
    auto traces(auto project) const
    {
        if (runs_.empty())
        {
            throw std::invalid_argument("Add a trajectory before comparing");
        }
        auto fig = figure::xy();
        for (const auto &[label, source, data] : runs_)
        {
            const auto values = std::invoke(project, data);
            if (fig.lines().empty())
            {
                fig.ylabel(values.name()).title(values.name());
            }
            fig.line(data.time(), values.named(label));
        }
        return fig;
    }

  public:
    /// Start an incremental comparison.
    comparison() = default;

    /// Borrow one or more named trajectory variables without copying their frames.
    template <class... T>
        requires(sizeof...(T) > 0 && (std::same_as<std::remove_cv_t<T>, history> && ...))
    explicit comparison(T &...sources)
    {
        (add(sources), ...);
    }

    /// Borrow a stable collection of recordings, including spans.
    template <std::ranges::borrowed_range Range>
        requires std::same_as<std::ranges::range_value_t<Range>, history> &&
                 std::is_lvalue_reference_v<std::ranges::range_reference_t<Range>>
    explicit comparison(Range &&sources)
    {
        for (const auto &source : sources)
        {
            add(source);
        }
    }

    /// Resolve solver names from metadata and disambiguate repeated configurations.
    comparison &add(const history &source)
    {
        /* Manual trajectories have no run metadata and therefore no method name. */
        const auto base =
            source.metadata().transform([](const auto &run) { return run.settings->method; }).value_or("Run");
        std::string label = base.empty() ? "Run" : base;
        const auto original = label;
        for (std::size_t i = 2; contains(label); ++i)
        {
            label = std::format("{} ({})", original, i);
        }
        return add(std::move(label), source);
    }
    comparison &add(const history &&) = delete;

    /// Require unique legend entries and compatible physical scales.
    comparison &add(std::string label, const history &source)
    {
        if (!detail::valid_label(label) || contains(label))
        {
            throw std::invalid_argument("Expected a unique run label");
        }
        check_units(source);
        runs_.push_back({std::move(label), &source, measurements<R>(source)});
        return *this;
    }
    comparison &add(std::string, const history &&) = delete;

    /// Compare each other run against a borrowed solution on the same physical grid.
    comparison &reference(const history &source)
    {
        check_units(source);
        reference_ = &source;
        return *this;
    }
    comparison &reference(const history &&) = delete;

    /// Plot the largest position difference across matching particle IDs.
    [[nodiscard]] auto position_error() const
    {
        return errors(false);
    }
    /// Plot the largest velocity difference across matching particle IDs.
    [[nodiscard]] auto velocity_error() const
    {
        return errors(true);
    }

    /// Overlay one XY trajectory per particle and run.
    [[nodiscard]] auto xy() const
    {
        return projection<0, 1>(figure::xy());
    }
    /// Overlay XZ trajectories.
    [[nodiscard]] auto xz() const
    {
        return projection<0, 2>(figure::xy());
    }
    /// Overlay YZ trajectories.
    [[nodiscard]] auto yz() const
    {
        return projection<1, 2>(figure::xy());
    }
    /// Overlay all spatial trajectories in one view.
    [[nodiscard]] auto xyz(view camera = {}) const
    {
        return projection<0, 1, 2>(figure::xyz(camera));
    }
    /// Compare total energies.
    [[nodiscard]] auto energy() const
    {
        return traces(&measurements<R>::total_energy);
    }
    /// Compare signed energy changes relative to each run's initial energy.
    [[nodiscard]] auto energy_error() const
    {
        return traces(&measurements<R>::energy_error);
    }
    /// Compare the magnitude of the change in linear momentum.
    [[nodiscard]] auto momentum_error() const
    {
        return traces(&measurements<R>::momentum_error);
    }
    /// Compare absolute angular momentum drift even when initial angular momentum vanishes.
    [[nodiscard]] auto angular_momentum_error() const
    {
        return traces(&measurements<R>::angular_momentum_error);
    }
    /// Compare barycenter drift relative to uniform motion.
    [[nodiscard]] auto center_of_mass_drift() const
    {
        return traces(&measurements<R>::center_of_mass_drift);
    }

    /// Compare orbital elements of the same pair of stable IDs in each run.
    [[nodiscard]] auto semi_major_axis(astro::particle::particle_id primary, astro::particle::particle_id target) const
    {
        return elements(primary, target, &orbit::semi_major_axis);
    }
    /// Compare eccentricity on independently sampled clocks.
    [[nodiscard]] auto eccentricity(astro::particle::particle_id primary, astro::particle::particle_id target) const
    {
        return elements(primary, target, &orbit::eccentricity);
    }
    /// Compare inclination in radians.
    [[nodiscard]] auto inclination(astro::particle::particle_id primary, astro::particle::particle_id target) const
    {
        return elements(primary, target, &orbit::inclination);
    }
    /// Preserve gaps in the orbital period of unbound states.
    [[nodiscard]] auto period(astro::particle::particle_id primary, astro::particle::particle_id target) const
    {
        return elements(primary, target, &orbit::period);
    }

  private:
    /// Project one orbital field from each run.
    figure::builder<2> elements(astro::particle::particle_id primary, astro::particle::particle_id target,
                                series orbit::*member) const
    {
        if (runs_.empty())
        {
            throw std::invalid_argument("Add a trajectory before comparing");
        }
        auto fig = figure::xy();
        for (const auto &[label, source, data] : runs_)
        {
            const orbit pair(*source, primary, target);
            const auto &values = pair.*member;
            if (fig.lines().empty())
            {
                fig.ylabel(values.name()).title(values.name());
            }
            fig.line(data.time(), values.named(label));
        }
        return fig;
    }

    /// Require actual matching samples, never approximate one solution on the other grid.
    figure::builder<2> errors(bool velocity) const
    {
        if (!reference_)
        {
            throw std::invalid_argument("Select a reference trajectory first");
        }
        check_units(*reference_);
        auto fig = figure::xy();
        for (const auto &[label, source, data] : runs_)
        {
            if (source == reference_)
            {
                continue;
            }
            const auto [positions, speeds] = astro::analysis::differences(*source, *reference_);
            if (velocity && speeds.empty())
            {
                throw std::invalid_argument("Velocity comparison needs velocities");
            }
            const auto [length, mass, time] = detail::labels(*source);
            const auto unit = velocity ? (time.empty() || length.empty() ? "" : length + "/" + time) : length;
            fig.line(data.time(), detail::numeric_column(label, velocity ? speeds : positions, unit));
        }
        if (fig.lines().empty())
        {
            throw std::invalid_argument("Add a run other than the reference");
        }
        fig.ylabel(velocity ? "Maximum velocity error" : "Maximum position error");
        return fig;
    }

    /// Check the legend namespace before adding a run.
    bool contains(std::string_view label) const
    {
        return std::ranges::find(runs_, label, &entry::label) != runs_.end();
    }
};

template <class R, class... T> comparison(const astro::nbody::trajectory<R> &, T &...) -> comparison<R>;
template <std::ranges::borrowed_range Range>
    requires requires { typename std::ranges::range_value_t<Range>::coordinates_type; }
comparison(Range &&) -> comparison<decltype(std::declval<std::ranges::range_reference_t<Range>>().time(0))>;
} // namespace plots
