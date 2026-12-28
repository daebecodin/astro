/* Exercise adaptive configuration and retries independently of a specific integration method. */
#include "core/ode/base/ode_adaptive.h"

#include "test_system.h"

#include <deque>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <utility>

namespace
{
using namespace astro;
template <math::floating_point real> struct AdaptiveSolver : ode::ode_adaptive<AdaptiveSolver<real>, real>
{
    using Base = ode::ode_adaptive<AdaptiveSolver<real>, real>;
    using Base::clamp_timestep;
    explicit AdaptiveSolver(real dt) : Base("Test", "Adaptive", dt)
    {
    }

    /** Script the controller while computing a real candidate from the callback. */
    std::deque<typename Base::step_result> results;

  private:
    friend Base;
    ode::state<real> trial_;
    ode::derivative<real> slope_;

    typename Base::step_result step_(ode::ode_function<real> auto &function, real dt)
    {
        const auto result = results.at(0);
        results.pop_front();
        slope_.resize(this->get_size());
        this->evaluate(function, this->t_, this->sol_, slope_);
        trial_ = this->sol_;
        ode::add_scaled(trial_, slope_, dt);
        return result;
    }

    void commit_() noexcept
    {
        std::swap(this->sol_, trial_);
    }
};

template <typename real> class OdeAdaptiveTest : public ::testing::Test
{
  protected:
    AdaptiveSolver<real> solver{real{0.25}};
    const ode::testing::TestSystem<real> system{};

    void initialize(real t = 0)
    {
        ode::state<real> state;
        state.resize(1);
        state.pos.x[0] = 1;
        state.vel.x[0] = 2;
        solver.initialize(t, state);
    }

    void expect_initial_solution() const
    {
        EXPECT_EQ(solver.get_t(), 0);
        EXPECT_EQ(solver.get_nstep(), 0u);
        EXPECT_EQ(solver.get_sol().pos.x[0], 1);
        EXPECT_EQ(solver.get_sol().vel.x[0], 2);
    }
};

using ScalarTypes = ::testing::Types<float, double>;
TYPED_TEST_SUITE(OdeAdaptiveTest, ScalarTypes);

TYPED_TEST(OdeAdaptiveTest, Defaults)
{
    using real = TypeParam;
    const auto &solver = this->solver;
    EXPECT_EQ(solver.get_dt(), real{0.25});
    EXPECT_EQ(solver.get_atol(), real{1e-6});
    EXPECT_EQ(solver.get_rtol(), real{1e-6});
    EXPECT_EQ(solver.get_dt_min(), std::numeric_limits<real>::min());
    EXPECT_EQ(solver.get_dt_max(), std::numeric_limits<real>::max());
    EXPECT_EQ(solver.get_nreject(), 0u);
    EXPECT_EQ(solver.get_max_retries(), 100u);
    EXPECT_THROW(AdaptiveSolver<real>{0}, std::invalid_argument);
    EXPECT_THROW(AdaptiveSolver<real>{std::numeric_limits<real>::denorm_min()}, std::invalid_argument);
}

TYPED_TEST(OdeAdaptiveTest, SolveEndsOnTargetDespiteRoundoff)
{
    ode::state<TypeParam> initial;
    initial.resize(1);
    for (const std::size_t steps : {10, 100})
    {
        AdaptiveSolver<TypeParam> solver{TypeParam{1} / steps};
        solver.initialize(0, initial);
        const TypeParam dt = solver.get_dt();
        solver.results.assign(steps, {0, dt});
        TypeParam last{};
        auto accepted = [&] { last = solver.get_t(); };
        solver.solve(this->system, 1, accepted);
        EXPECT_EQ(solver.get_nstep(), steps);
        EXPECT_EQ(solver.get_t(), 1);
        EXPECT_EQ(last, 1);
    }
}

TYPED_TEST(OdeAdaptiveTest, StepFactorStaysWithinItsLimits)
{
    using real = TypeParam;
    constexpr ode::detail::step_limits<real> limits{.safety = real{0.5}, .shrink = real{0.25}, .growth = 4};
    /* 16^(−1/2) = 1/4 and (1/16)^(−1/2) = 4, before the safety factor of one half. */
    EXPECT_EQ(limits.factor(real{1}, 2), real{0.5});
    EXPECT_EQ(limits.factor(real{0.0625}, 2), real{2});
    EXPECT_EQ(limits.factor(real{16}, 2), limits.shrink);
    EXPECT_EQ(limits.factor(real{1e-20}, 2), limits.growth);
    EXPECT_EQ(limits.factor(real{0}, 2), limits.growth);
}

TYPED_TEST(OdeAdaptiveTest, ScaledTimestepSaturatesInsteadOfOverflowing)
{
    using real = TypeParam;
    constexpr real largest = std::numeric_limits<real>::max();
    EXPECT_EQ(ode::detail::scaled_timestep(real{2}, 3.0), real{6});
    EXPECT_EQ(ode::detail::scaled_timestep(real{2}, 0.25), real{0.5});
    EXPECT_EQ(ode::detail::scaled_timestep(largest, 0.5), largest / 2);
    EXPECT_EQ(ode::detail::scaled_timestep(largest / 2, 4.0), largest);
    EXPECT_EQ(ode::detail::scaled_timestep(largest / 4, 4.0), largest);
}

/* These rules do not depend on the number type, so each one is checked once. */
using AdaptiveStepRules = OdeAdaptiveTest<double>;

/// Each setter changes only what it names, and a change to one tolerance keeps the other.
TEST_F(AdaptiveStepRules, SettingsChangeAloneOrInPairs)
{
    solver.set_tolerances(1e-8, 1e-4);
    solver.set_atol(0);
    EXPECT_EQ(solver.get_atol(), 0);
    EXPECT_EQ(solver.get_rtol(), 1e-4);

    solver.set_tolerances(1e-8, 0);
    solver.set_rtol(1e-5);
    EXPECT_EQ(solver.get_atol(), 1e-8);
    EXPECT_EQ(solver.get_rtol(), 1e-5);

    solver.set_max_retries(0);
    EXPECT_EQ(solver.get_max_retries(), 0u);
    solver.set_max_retries(3);
    EXPECT_EQ(solver.get_max_retries(), 3u);
    EXPECT_EQ(solver.get_nreject(), 0u);
}

TEST_F(AdaptiveStepRules, InvalidUpdatesPreserveBothTolerances)
{
    using limits = std::numeric_limits<double>;
    solver.set_tolerances(0, 1e-4);
    EXPECT_THROW(solver.set_rtol(0), std::invalid_argument);
    EXPECT_THROW(solver.set_tolerances(0, 0), std::invalid_argument);
    for (const double invalid : {-1., limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW(solver.set_atol(invalid), std::invalid_argument);
        EXPECT_THROW(solver.set_rtol(invalid), std::invalid_argument);
        EXPECT_THROW(solver.set_tolerances(1, invalid), std::invalid_argument);
        EXPECT_EQ(solver.get_atol(), 0);
        EXPECT_EQ(solver.get_rtol(), 1e-4);
    }
}

/// Tighter bounds move the current step. A step outside the bounds is refused, also through the base class.
TEST_F(AdaptiveStepRules, BoundsLimitTheConfiguredStep)
{
    ode::ode_base<AdaptiveSolver<double>, double> &base = solver;
    solver.set_dt_bounds(0.125, 1);
    EXPECT_EQ(solver.get_dt(), 0.25);
    solver.set_dt(0.125);
    EXPECT_THROW(solver.set_dt(0.0625), std::invalid_argument);
    EXPECT_EQ(solver.get_dt(), 0.125);
    base.set_dt(1);
    EXPECT_THROW(base.set_dt(2), std::invalid_argument);
    EXPECT_EQ(solver.get_dt(), 1);

    solver.set_dt_max(0.5);
    EXPECT_EQ(solver.get_dt(), 0.5);
    solver.set_dt(0.25);
    solver.set_dt_min(0.5);
    EXPECT_EQ(solver.get_dt(), 0.5);
    EXPECT_EQ(solver.get_dt_min(), solver.get_dt_max());
}

TEST_F(AdaptiveStepRules, InvalidBoundsPreserveConfiguration)
{
    using limits = std::numeric_limits<double>;
    solver.set_dt_bounds(0.125, 1);
    for (const double invalid : {0., -1., limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW(solver.set_dt_min(invalid), std::invalid_argument);
        EXPECT_THROW(solver.set_dt_max(invalid), std::invalid_argument);
        EXPECT_THROW(solver.set_dt(invalid), std::invalid_argument);
    }
    EXPECT_THROW(solver.set_dt_bounds(2, 1), std::invalid_argument);
    EXPECT_EQ(solver.get_dt_min(), 0.125);
    EXPECT_EQ(solver.get_dt_max(), 1);
    EXPECT_EQ(solver.get_dt(), 0.25);
}

TEST_F(AdaptiveStepRules, ControllerProposalsDoNotModifyCurrentStep)
{
    using limits = std::numeric_limits<double>;
    solver.set_dt_bounds(0.125, 1);
    EXPECT_EQ(solver.clamp_timestep(0.0625), 0.125);
    EXPECT_EQ(solver.clamp_timestep(0.5), 0.5);
    EXPECT_EQ(solver.clamp_timestep(2), 1);
    EXPECT_THROW((void)solver.clamp_timestep(limits::infinity()), std::range_error);
    EXPECT_THROW((void)solver.clamp_timestep(limits::quiet_NaN()), std::range_error);
    EXPECT_EQ(solver.get_dt(), 0.25);
}

TEST_F(AdaptiveStepRules, AcceptsBoundaryAndClampsNextStep)
{
    initialize();
    solver.set_dt_max(0.5);
    solver.set_max_retries(0);
    solver.results = {{1, 2}};
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.25);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1.5);
    EXPECT_EQ(solver.get_dt(), 0.5);
    EXPECT_EQ(solver.get_nstep(), 1u);
    EXPECT_EQ(solver.get_nreject(), 0u);
    EXPECT_EQ(solver.get_neval(), 1u);
}

TEST_F(AdaptiveStepRules, RetriesFromAcceptedStateWithFreshBudgetPerStep)
{
    initialize();
    solver.set_max_retries(2);
    solver.results = {{3, 0.125}, {2, 0.0625}, {0.5, 0.25}, {2, 0.125}, {0, 0.5}};
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.0625);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1.125);
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nreject(), 2u);
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.1875);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1.375);
    EXPECT_EQ(solver.get_dt(), 0.5);
    EXPECT_EQ(solver.get_nstep(), 2u);
    EXPECT_EQ(solver.get_nreject(), 3u);
    EXPECT_EQ(solver.get_neval(), 5u);
}

TEST_F(AdaptiveStepRules, LimitExcludesInitialAttempt)
{
    initialize();
    solver.set_max_retries(1);
    solver.results = {{2, 0.125}, {2, 0.0625}, {0, 0.25}};
    EXPECT_THROW(solver.step(system), std::runtime_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_nreject(), 2u);
    EXPECT_EQ(solver.get_neval(), 2u);
    EXPECT_EQ(solver.get_dt(), 0.125);
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.125);
}

/// A retry must be shorter than the attempt before it, and a rejected short remainder must not grow.
TEST_F(AdaptiveStepRules, RetriesThatCannotShrinkFail)
{
    initialize();
    solver.results = {{2, 0.5}};
    EXPECT_THROW(solver.step(system), std::runtime_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nreject(), 1u);

    solver.set_dt_min(0.125);
    solver.results = {{2, 0.03125}};
    EXPECT_THROW(solver.solve(system, 0.0625), std::runtime_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nreject(), 2u);

    solver.results = {{2, 0.0625}, {2, 0.0625}};
    EXPECT_THROW(solver.step(system), std::runtime_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_dt(), 0.125);
    EXPECT_EQ(solver.get_nreject(), 4u);
    EXPECT_EQ(solver.get_neval(), 4u);
}

TEST_F(AdaptiveStepRules, InvalidControllerResultsNeverCommit)
{
    using limits = std::numeric_limits<double>;
    initialize();
    solver.results = {{-1, 1}, {limits::quiet_NaN(), 1}, {limits::infinity(), 1}, {0, limits::quiet_NaN()}};
    for (int i = 0; i < 3; ++i)
    {
        EXPECT_THROW(solver.step(system), std::domain_error);
    }
    EXPECT_THROW(solver.step(system), std::range_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_neval(), 4u);
    EXPECT_EQ(solver.get_nreject(), 0u);
    EXPECT_EQ(solver.get_dt(), 0.25);
}

TEST_F(AdaptiveStepRules, CallbackFailureAfterRejection)
{
    initialize();
    solver.results = {{2, 0.125}, {0, 1}};
    auto callback = [&](double t, const auto &state, auto &out) {
        if (solver.get_neval() == 1)
        {
            throw std::runtime_error("Derivative failed");
        }
        system(t, state, out);
    };
    EXPECT_THROW(solver.step(callback), std::runtime_error);
    expect_initial_solution();
    EXPECT_EQ(solver.get_neval(), 1u);
    EXPECT_EQ(solver.get_nreject(), 1u);
}

TEST_F(AdaptiveStepRules, InvalidStartsFailBeforeAnyEvaluation)
{
    using limits = std::numeric_limits<double>;
    solver.results = {{0, 1}};
    EXPECT_THROW(solver.step(system), std::logic_error);
    EXPECT_THROW(solver.solve(system, 1), std::logic_error);
    initialize(1);
    for (const double duration : {0., -1., limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW(solver.solve(system, duration), std::invalid_argument);
    }
    EXPECT_THROW(solver.solve(system, limits::min()), std::range_error);
    EXPECT_EQ(solver.get_t(), 1);
    initialize(limits::max());
    EXPECT_THROW(solver.step(system), std::range_error);
    EXPECT_EQ(solver.get_neval(), 0u);
    EXPECT_EQ(solver.results.size(), 1u);
}

/* The scripted error estimate misses the bad value, so only the check after the loop can see it. */
TEST_F(AdaptiveStepRules, SolveRejectsANonFiniteFinalState)
{
    const auto broken = [this](double t, const ode::state<double> &state, ode::derivative<double> &out) {
        system(t, state, out);
        out.dvdt.x[0] = std::numeric_limits<double>::infinity();
    };
    initialize();
    solver.results = {{0, 0.25}};
    EXPECT_THROW(solver.solve(broken, 0.25), std::runtime_error);
    EXPECT_EQ(solver.get_nstep(), 1u);
}

TEST_F(AdaptiveStepRules, ExplicitStepUsesRequestedFirstAttempt)
{
    initialize();
    solver.set_dt_bounds(0.125, 1);
    solver.results = {{0, 0.125}, {2, 0.25}, {0, 1}};
    EXPECT_THROW(solver.step(system, 0.0625), std::invalid_argument);
    EXPECT_THROW(solver.step(system, 2), std::invalid_argument);
    EXPECT_EQ(solver.get_neval(), 0u);
    solver.step(system, 0.5);
    EXPECT_EQ(solver.get_t(), 0.5);
    EXPECT_EQ(solver.get_dt(), 0.125);
    solver.step(system, 1);
    EXPECT_EQ(solver.get_t(), 0.75);
    EXPECT_EQ(solver.get_dt(), 1);
    EXPECT_EQ(solver.get_nreject(), 1u);
}

TEST_F(AdaptiveStepRules, CallbacksSkipRejectedAttempts)
{
    initialize();
    solver.results = {{2, 0.125}, {0, 0.25}, {0, 0.25}, {2, 0.125}, {0, 0.25}};
    std::size_t calls = 0;
    auto accepted = [&] { EXPECT_EQ(solver.get_nstep(), ++calls); };
    solver.solve(system, 0.25, accepted);
    solver.solve_steps(system, 1, accepted);
    EXPECT_EQ(calls, 3u);
    EXPECT_EQ(solver.get_last_dt(), 0.125);
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nreject(), 2u);
}

TEST_F(AdaptiveStepRules, SolveStepsCountsAcceptedSteps)
{
    solver.solve_steps(system, 0);
    EXPECT_THROW(solver.solve_steps(system, 1), std::logic_error);
    initialize();
    solver.results = {{2, 0.125}, {0, 0.5}, {1, 0.25}, {0, 1}};
    solver.solve_steps(system, 2);
    EXPECT_EQ(solver.get_nstep(), 2u);
    EXPECT_EQ(solver.get_nreject(), 1u);
    EXPECT_EQ(solver.get_neval(), 3u);
    EXPECT_EQ(solver.get_t(), 0.625);
    ode::solve_steps(solver, system, 1);
    EXPECT_EQ(solver.get_t(), 0.875);
    EXPECT_EQ(solver.get_nstep(), 3u);
}

TEST_F(AdaptiveStepRules, DurationIsRelativeAndFinalRemainderMayBeShort)
{
    initialize(2);
    solver.set_dt_min(0.125);
    solver.results = {{0, 0.5}, {1, 0.25}, {0, 0.5}};
    solver.solve(system, 0.3125);
    EXPECT_EQ(solver.get_t(), 2.3125);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1.625);
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_dt_min(), 0.125);
    solve(solver, system, 0.0625);
    EXPECT_EQ(solver.get_t(), 2.375);
    EXPECT_EQ(solver.get_nstep(), 3u);
    EXPECT_EQ(solver.get_dt(), 0.5);
}

TEST_F(AdaptiveStepRules, RetryRecomputesRemainingDuration)
{
    initialize();
    solver.results = {{2, 0.0625}, {0, 0.5}, {0, 0.25}};
    ode::solve(solver, system, 0.1875);
    EXPECT_EQ(solver.get_t(), 0.1875);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1.375);
    EXPECT_EQ(solver.get_nstep(), 2u);
    EXPECT_EQ(solver.get_nreject(), 1u);
}
} // namespace
