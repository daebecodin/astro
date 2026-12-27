#pragma once

#include "math/numeric/error.h"
#include "measurements.h"

#include <cstddef>
#include <optional>
#include <vector>

namespace astro::analysis
{
/** Drift magnitudes. Relative energy error is undefined when the reference energy is zero. */
template <math::floating_point real> struct conservation_error
{
    real time, energy_error;
    std::optional<real> relative_energy_error;
    real momentum_drift, angular_momentum_drift, center_of_mass_drift;
};

/**
 * Signed change of a conserved quantity relative to its initial size, (E − E₀) / |E₀|.
 *
 * Dividing by the magnitude keeps the sign of the change, so a bound orbit with negative energy
 * still reports a positive value when it gains energy. The result is empty when the initial
 * value is zero, because the ratio is undefined there. Callers choose what that means:
 *
 *   relative_change(energy, initial).value_or(0)       // use a default
 *   relative_change(energy, initial).transform(...)    // continue only when it is defined
 */
template <math::floating_point real>
[[nodiscard]] constexpr std::optional<real> relative_change(real value, real initial)
{
    if (numeric::zero(initial))
    {
        return std::nullopt;
    }
    return (value - initial) / numeric::absolute_value(initial);
}

/** Compare R(t) with the inertial trajectory R₀ + V₀(t − t₀). */
template <math::floating_point real>
[[nodiscard]] constexpr conservation_error<real> conservation(const measurements<real> &initial,
                                                              const measurements<real> &current)
{
    using math::error::absolute_error;
    const auto dt = current.time - initial.time;
    const auto expected = math::vec::add_scaled(initial.center, initial.center_velocity, dt);
    const auto relative = relative_change(current.energy(), initial.energy()).transform([](real change) {
        return numeric::absolute_value(change);
    });

    return {.time = current.time,
            .energy_error = absolute_error(current.energy(), initial.energy()),
            .relative_energy_error = relative,
            .momentum_drift = absolute_error(current.momentum, initial.momentum),
            .angular_momentum_drift = absolute_error(current.angular_momentum, initial.angular_momentum),
            .center_of_mass_drift = absolute_error(current.center, expected)};
}

namespace detail
{
/** Project drift values as they are computed to avoid a second history allocation. */
template <math::floating_point R, typename Project>
auto conservation_series(const nbody::trajectory<R> &history, Project project)
{
    using result_type = std::invoke_result_t<Project, conservation_error<R>>;
    std::vector<result_type> result;
    if (!history.frame_count())
    {
        return result;
    }

    const recorded_system system(history);
    const auto initial = system.at(0).measure();
    result.reserve(history.frame_count());
    result.push_back(project(conservation(initial, initial)));
    for (std::size_t i = 1; i < history.frame_count(); ++i)
    {
        result.push_back(project(conservation(initial, system.at(i).measure())));
    }
    return result;
}
} // namespace detail

/** Use the first saved frame as the reference, which may be later than the run start. */
template <math::floating_point real>
[[nodiscard]] std::vector<conservation_error<real>> conservation(const nbody::trajectory<real> &history)
{
    return detail::conservation_series(history, [](auto error) { return error; });
}
} // namespace astro::analysis
