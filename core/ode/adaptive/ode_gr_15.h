#pragma once

#include "core/ode/base/ode_adaptive.h"
#include "core/ode/util/coefficients/gr_15.h"

#include <array>
#include <type_traits>
#include <vector>

namespace astro::ode
{
/** Fifteenth-order Gauss–Radau for r' = v, v' = a(t, r, v).
 * The callback supplies acceleration in dvdt. The solver integrates it twice.
 */
template <math::floating_point real = double> class ode_gr15 : public ode_adaptive<ode_gr15<real>, real>
{
    using base_type = ode_adaptive<ode_gr15<real>, real>;
    friend base_type;

  public:
    /**
     * PRS23 resolves individual dynamical timescales. Global tracks the highest coefficient.
     *
     * Use global with double. In float, rounding noise can dominate that coefficient. A smaller
     * step does not reduce the noise, so the step can shrink until it no longer advances time
     * and the run throws std::range_error.
     */
    enum class controller
    {
        prs23,
        global
    };

    explicit ode_gr15(real dt, controller controller = controller::prs23);
    [[nodiscard]] controller get_controller() const noexcept
    {
        return controller_;
    }
    void set_controller(controller controller) noexcept
    {
        controller_ = controller;
    }

  private:
    /* Divided differences amplify rounding. Keep the polynomial at least double. */
    using wide = std::common_type_t<real, double>;
    using coefficient_type = coefficients::gr15<wide>;
    /* Coefficients b₀ … b₆ of the acceleration polynomial. Its last term scales as dt^terms. */
    static constexpr int terms = 7;
    using polynomial = std::array<wide, terms>;
    using typename base_type::step_result;

    /*
     * Both controllers share these limits. A step that grew by more than limits.growth cannot
     * come from a controller, so the stored polynomial is not extrapolated across it.
     */
    static constexpr detail::step_limits<wide> limits{.safety = 0.9, .shrink = 0.25, .growth = 4};

    /* Corrector passes before the step is rejected and halved. */
    static constexpr unsigned max_sweeps = 12;

    /* The base class retries a step whose error exceeds one. Use this when no estimate exists. */
    static constexpr real rejected_error = 2;

    /** Ask for a retry with half the timestep. */
    static constexpr step_result reject(real dt)
    {
        return {rejected_error, dt / 2};
    }

    /* Each axis occupies one contiguous block of particle polynomials. */
    controller controller_;
    std::vector<polynomial> accepted_;
    std::vector<polynomial> prediction_;
    std::vector<polynomial> prediction_error_;
    std::vector<polynomial> coefficients_;
    state<real> trial_;
    derivative<real> slope_;
    vec3_soa<real> initial_acceleration_;
    real previous_dt_{};
    real trial_dt_{};

    void refine_coefficients(real dt);
    void predict(wide s);
    bool correct(std::size_t node);
    void evaluate_acceleration(ode_function<real> auto &function, real t, const state<real> &state);
    step_result global_timestep(real dt) const;
    step_result prs23_timestep(real dt) const;
    step_result step_(ode_function<real> auto &function, real dt);
    void commit_() noexcept;
};
} // namespace astro::ode

#include "ode_gr_15.tpp"
