#pragma once

#include "core/settings.h"
#include "math/storage/vec3_soa.h"
#include "math/vector/vec.h"
#include "ode_gr_15.h"
#include "math/throw_if.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <limits>
#include <stdexcept>
#include <utility>

namespace astro::ode
{
namespace detail::radau
{
/**
 * Integrate b₀ s + … + bₙ sⁿ⁺¹ once and twice over a step fraction s with Horner's scheme.
 * Returns the velocity and position terms, still missing the constant acceleration.
 */
template <math::floating_point wide, std::size_t terms>
[[nodiscard]] constexpr std::pair<wide, wide> integrate(const std::array<wide, terms> &b, wide s)
{
    wide dv = 0, dr = 0;
    for (int k = static_cast<int>(terms) - 1; k >= 0; --k)
    {
        const wide term = b[k] / (k + 2);
        dv = s * (dv + term);
        dr = s * (dr + term / (k + 3));
    }
    return {dv, dr};
}

/** Evaluate the polynomial at s, together with the sum of its term sizes to measure cancellation. */
template <math::floating_point wide, std::size_t terms>
[[nodiscard]] std::pair<wide, wide> evaluate(const std::array<wide, terms> &b, wide s)
{
    wide value = 0, magnitude = 0;
    for (int k = static_cast<int>(terms) - 1; k >= 0; --k)
    {
        value = s * (b[k] + value);
        magnitude = s * (std::abs(b[k]) + magnitude);
    }
    return {value, magnitude};
}

/** Largest absolute coordinate over all particles, or zero for an empty field. */
template <math::floating_point wide, math::floating_point real>
[[nodiscard]] wide largest_component(const vec3_soa<real> &field)
{
    const auto &[x, y, z] = field;
    wide largest = 0;
    for (std::size_t i = 0; i < x.size(); ++i)
    {
        largest = std::max({largest, std::abs(wide(x[i])), std::abs(wide(y[i])), std::abs(wide(z[i]))});
    }
    return largest;
}

/** Acceleration, dt · jerk and dt² · snap along one axis at the end of the step, where s = 1. */
template <math::floating_point wide> struct endpoint_derivatives
{
    wide acceleration{}, jerk{}, snap{};
};

/** Differentiate a₀ + b₀ s + … + bₙ sⁿ⁺¹ and evaluate the results at s = 1. */
template <math::floating_point wide, std::size_t terms>
[[nodiscard]] constexpr endpoint_derivatives<wide> differentiate(const std::array<wide, terms> &b, wide initial)
{
    endpoint_derivatives<wide> result{.acceleration = initial};
    auto &[acceleration, jerk, snap] = result;
    for (std::size_t k = 0; k < terms; ++k)
    {
        acceleration += b[k];
        jerk += (k + 1) * b[k];
        snap += k * (k + 1) * b[k];
    }
    return result;
}

/** Inverse dynamical timescale of one body, √((j / a)² + s / a), from the sizes of its
 * acceleration a, jerk j and snap s. */
template <math::floating_point wide> [[nodiscard]] wide dynamical_rate(wide acceleration, wide jerk, wide snap)
{
    return std::hypot(jerk / acceleration, std::sqrt(snap / acceleration));
}

/** Numerator of the PRS23 step factor, √2 (scale · ε)^(1/order). Divide it by a rate already multiplied by dt. */
template <math::floating_point wide> [[nodiscard]] wide prs23_root(wide scaled_tolerance, int order)
{
    return std::sqrt(wide{2}) * std::pow(scaled_tolerance, wide{1} / order);
}
} // namespace detail::radau

namespace radau = detail::radau;

template <math::floating_point real>
ode_gr15<real>::ode_gr15(real dt, controller controller)
    : base_type("GR15", "Gauss-Radau 15", dt), controller_(controller)
{
    /* Float force samples limit the resolution of the seventh difference. */
    constexpr real default_rtol = std::is_same_v<real, float> ? real{1e-3} : real{1e-9};
    this->set_tolerances(0, default_rtol);
}

/** Translate a(1 + q s) with q = trial dt / accepted dt. The callback supplies a(1).
 * Start cold after reset or a large jump. A retry always uses the last accepted polynomial.
 */
template <math::floating_point real> void ode_gr15<real>::refine_coefficients(real dt)
{
    const wide q = this->nstep_ ? wide(dt) / previous_dt_ : 0;
    for (std::size_t i = 0; i < coefficients_.size(); ++i)
    {
        const auto &accepted = accepted_[i];
        auto &trial = coefficients_[i];
        auto &predicted = prediction_[i];
        trial.fill(0);
        predicted.fill(0);
        if (q == 0 || q > limits.growth)
        {
            continue;
        }

        wide power = q;
        for (std::size_t k = 0; k < trial.size(); ++k)
        {
            for (std::size_t j = k; j < accepted.size(); ++j)
            {
                predicted[k] += coefficient_type::binomial[j + 1][k + 1] * accepted[j];
            }
            predicted[k] *= power;
            /* Carry the previous extrapolation error into the initial guess only. */
            trial[k] = predicted[k] + prediction_error_[i][k];
            power *= q;
        }
    }
}

/** Integrate a(s) = a0 + b[0] s + ... + b[6] s^7 once for v and twice for r.
 * TODO: Measure long-orbit drift before adding persistent compensated sums.
 */
template <math::floating_point real> void ode_gr15<real>::predict(wide s)
{
    const wide h = s * trial_dt_;
    std::size_t index = 0;
    const auto axis = [&](const auto &r, const auto &v, const auto &a, auto &pos, auto &vel) {
        for (std::size_t i = 0; i < r.size(); ++i)
        {
            const auto [dv, dr] = radau::integrate(coefficients_[index++], s);
            vel[i] = static_cast<real>(v[i] + h * (a[i] + dv));
            pos[i] = static_cast<real>(r[i] + h * (v[i] + h * (a[i] / wide{2} + dr)));
        }
    };
    const auto &[r, v] = this->sol_;
    auto &[pos, vel] = trial_;
    math::detail::for_each_axis(axis, r, v, initial_acceleration_, pos, vel);
}

/** Update b directly with the Newton correction. Its leading term is the divided
 * difference correction, so no separate array of g coefficients is needed.
 */
template <math::floating_point real> bool ode_gr15<real>::correct(std::size_t node)
{
    const wide s = coefficient_type::nodes[node];
    const auto &row = coefficient_type::correction[node];
    wide change = 0, scale = 0;
    std::size_t index = 0;
    const auto axis = [&](const auto &start, const auto &sampled) {
        for (std::size_t i = 0; i < start.size(); ++i)
        {
            auto &b = coefficients_[index++];
            const auto [increment, magnitude] = radau::evaluate(b, s);
            const wide residual = (wide(sampled[i]) - start[i]) - increment;
            if (!std::isfinite(residual))
            {
                throw std::domain_error("Non-finite Radau correction");
            }
            change = std::max(change, std::abs(residual));
            /* Near zeros, cancelling terms can dwarf the acceleration itself. */
            scale = std::max(scale, std::abs(wide(start[i])) + magnitude);
            for (std::size_t k = 0; k < node; ++k)
            {
                b[k] += residual * row[k];
            }
        }
    };
    math::detail::for_each_axis(axis, initial_acceleration_, slope_.dvdt);
    return change <= numeric::roundoff<real>(settings::rounding::radau) * scale;
}

template <math::floating_point real>
void ode_gr15<real>::evaluate_acceleration(ode_function<real> auto &function, real t, const state<real> &state)
{
    this->evaluate(function, t, state, slope_);
    throw_if(!slope_.valid_size() || slope_.size() != state.size(), "State and derivative dimensions must match");
    for (std::size_t i = 0; i < state.size(); ++i)
    {
        if (!numeric::finite(slope_.dvdt.at(i)))
        {
            throw std::domain_error("Non-finite Radau acceleration");
        }
    }
}

/** The seventh coefficient scales as dt^7. Tolerances refer to acceleration. */
template <math::floating_point real> auto ode_gr15<real>::global_timestep(real dt) const -> step_result
{
    wide highest = 0;
    for (const auto &b : coefficients_)
    {
        highest = std::max(highest, std::abs(b.back()));
    }

    const wide scale = this->atol_ + this->rtol_ * radau::largest_component<wide>(slope_.dvdt);
    if (highest == 0)
    {
        return {0, detail::scaled_timestep(dt, limits.growth)};
    }
    if (scale == 0)
    {
        return reject(dt);
    }

    const wide error = highest / scale;
    const real limit = std::numeric_limits<real>::max();
    return {static_cast<real>(std::min(error, wide(limit))), detail::scaled_timestep(dt, limits.factor(error, terms))};
}

/** PRS23 (Pham, Rein and Spiegel). The fastest body limits the shared timestep.
 * At s = 1 the polynomial derivatives are dt * jerk and dt² * snap, so the
 * timescale below is already divided by dt. No extra force calls are needed.
 */
template <math::floating_point real> auto ode_gr15<real>::prs23_timestep(real dt) const -> step_result
{
    const auto n = this->get_size();
    const auto root = [](wide epsilon) { return radau::prs23_root(coefficient_type::prs23_scale * epsilon, terms); };
    /* Without an absolute tolerance every body has the same ε, so its slow root is computed only once. */
    const bool same_epsilon = numeric::zero(this->atol_);
    const wide shared_root = same_epsilon ? root(this->rtol_) : wide{0};
    wide factor = limits.growth;
    for (std::size_t i = 0; i < n; ++i)
    {
        const auto [ax, ay, az] = initial_acceleration_.at(i);
        if (ax == 0 && ay == 0 && az == 0)
        {
            continue;
        }

        const auto [end_x, jerk_x, snap_x] = radau::differentiate(coefficients_[i], wide(ax));
        const auto [end_y, jerk_y, snap_y] = radau::differentiate(coefficients_[n + i], wide(ay));
        const auto [end_z, jerk_z, snap_z] = radau::differentiate(coefficients_[2 * n + i], wide(az));
        const wide a = math::vec::magnitude(end_x, end_y, end_z);
        if (a == 0)
        {
            continue;
        }
        const wide rate = radau::dynamical_rate(a, math::vec::magnitude(jerk_x, jerk_y, jerk_z),
                                                math::vec::magnitude(snap_x, snap_y, snap_z));
        if (rate == 0)
        {
            continue;
        }

        const wide body_root = same_epsilon ? shared_root : root(this->rtol_ + this->atol_ / a);
        factor = std::min(factor, body_root / rate);
    }

    /* PRS23 estimates a timescale, not an embedded error. Retry only when the
     * proposed interval falls below limits.shrink times the attempted interval.
     */
    return {factor < limits.shrink ? rejected_error : real{0}, detail::scaled_timestep(dt, factor)};
}

template <math::floating_point real>
auto ode_gr15<real>::step_(ode_function<real> auto &function, real dt) -> step_result
{
    const auto n = this->get_size();
    accepted_.resize(3 * n);
    prediction_.resize(3 * n);
    prediction_error_.resize(3 * n);
    coefficients_.resize(3 * n);
    trial_.resize(n);
    slope_.resize(n);
    trial_dt_ = dt;
    evaluate_acceleration(function, this->t_, this->sol_);
    initial_acceleration_ = slope_.dvdt;
    refine_coefficients(dt);

    /* TODO: Track stagnation if force evaluations dominate difficult encounters. */
    for (unsigned sweep = 0; sweep < max_sweeps; ++sweep)
    {
        bool converged = true;
        for (std::size_t node = 1; node < coefficient_type::nodes.size(); ++node)
        {
            const wide s = coefficient_type::nodes[node];
            predict(s);
            evaluate_acceleration(function, this->t_ + static_cast<real>(s * dt), trial_);
            if (!correct(node))
            {
                converged = false;
            }
        }
        if (converged)
        {
            predict(1);
            check_sol_integrity(trial_);
            evaluate_acceleration(function, this->t_ + dt, trial_);
            return controller_ == controller::prs23 ? prs23_timestep(dt) : global_timestep(dt);
        }
    }
    return reject(dt);
}

template <math::floating_point real> void ode_gr15<real>::commit_() noexcept
{
    std::ranges::swap(this->sol_, trial_);
    /* Only a translated prediction has a meaningful residual. A reset or a
     * cold start clears history even when storage is reused for the same bodies.
     */
    const bool warm = this->nstep_ != 0 && wide(trial_dt_) / previous_dt_ <= limits.growth;
    for (std::size_t i = 0; i < coefficients_.size(); ++i)
    {
        for (std::size_t k = 0; k < coefficients_[i].size(); ++k)
        {
            prediction_error_[i][k] = warm ? coefficients_[i][k] - prediction_[i][k] : 0;
        }
    }
    accepted_.swap(coefficients_);
    previous_dt_ = trial_dt_;
}
} // namespace astro::ode
