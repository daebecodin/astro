/* Verify fixed-step timing, endpoint selection and evaluation accounting. */
#include "core/ode/fixed/ode_euler.h"
#include "test_integrator.h"
#include "test_system.h"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

namespace
{
using namespace astro;
using ode::endpoint;
using ode::testing::TestIntegrator;
using ode::testing::TestSystem;

/* Give each test a fresh one-particle state and a quarter-unit timestep. */
template <typename real> class OdeFixedTest : public ::testing::Test
{
  protected:
    TestIntegrator<real> solver{real{0.25}};
    const TestSystem<real> system{};
    ode::state<real> initial;

    void SetUp() override
    {
        initial.resize(1);
        auto &[initial_pos, initial_vel] = initial;
        initial_pos.x[0] = 1;
        initial_vel.x[0] = 2;
        solver.initialize(0, initial);
    }
};

using ScalarTypes = ::testing::Types<float, double>;
TYPED_TEST_SUITE(OdeFixedTest, ScalarTypes);

/* These rules do not depend on the number type, so each one is checked once. */
using FixedStepRules = OdeFixedTest<double>;

TEST_F(FixedStepRules, StepUsesTheConfiguredOrExplicitTimestep)
{
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.25);
    EXPECT_EQ(solver.get_nstep(), 1u);
    EXPECT_EQ(solver.get_neval(), 2u);
    solver.step(system, 0.125);
    EXPECT_EQ(solver.get_t(), 0.375);
    EXPECT_EQ(solver.get_dt(), 0.25);
    solver.step(system);
    EXPECT_EQ(solver.get_t(), 0.625);
}

TEST_F(FixedStepRules, CallbackIncludesShortenedFinalStep)
{
    std::vector<double> times;
    auto accepted = [&] { times.push_back(solver.get_t()); };
    solver.solve(system, 0.375, accepted, endpoint::exact);
    solver.solve_steps(system, 0, accepted);
    solver.solve_steps(system, 1, accepted);
    EXPECT_EQ(times, (std::vector<double>{0.25, 0.375, 0.625}));
}

TEST_F(FixedStepRules, SolveStepsTakesTheRequestedNumber)
{
    TestIntegrator<double> fresh{1};
    EXPECT_NO_THROW(fresh.solve_steps(system, 0));
    solver.solve_steps(system, 100);
    solver.solve_steps(system, 0);
    EXPECT_EQ(solver.get_t(), 25);
    EXPECT_EQ(solver.get_nstep(), 100u);
    EXPECT_EQ(solver.get_neval(), 200u);
}

TEST_F(FixedStepRules, EvaluatesTheCurrentStateAtTheTimesOfTheMethod)
{
    std::vector<double> times;
    auto rhs = [&](double t, const auto &state, auto &out) {
        times.push_back(t);
        EXPECT_EQ(&state, &solver.get_sol());
        system(t, state, out);
    };
    solver.solve(rhs, 0.375, endpoint::exact);
    EXPECT_EQ(times, (std::vector<double>{0, 0.125, 0.25, 0.3125}));
    EXPECT_EQ(solver.get_neval(), times.size());
}

TEST_F(FixedStepRules, FailedEvaluationDoesNotCountAsAStep)
{
    auto rhs = [&](double t, const auto &state, auto &out) {
        if (t > 0)
        {
            throw std::runtime_error("Failed midpoint evaluation");
        }
        system(t, state, out);
    };
    EXPECT_THROW(solver.step(rhs), std::runtime_error);
    EXPECT_EQ(solver.get_neval(), 1u);
    EXPECT_EQ(solver.get_nstep(), 0u);
    EXPECT_EQ(solver.get_t(), 0);
}

/// Each case solves from t = 0 with dt = 1/4. A duration halfway between two steps rounds down.
TEST_F(FixedStepRules, EachEndpointPolicyStopsWhereItSays)
{
    struct expectation
    {
        endpoint policy;
        double duration, stop, last_dt;
        std::size_t steps;
    };
    using enum endpoint;
    for (const auto &[policy, duration, stop, last_dt, steps] : {expectation{exact, 0.625, 0.625, 0.125, 3},
                                                                 {exact, 0.0625, 0.0625, 0.0625, 1},
                                                                 {fixed_step_before, 0.6875, 0.5, 0.25, 2},
                                                                 {fixed_step_after, 0.5625, 0.75, 0.25, 3},
                                                                 {fixed_step_nearest, 0.6875, 0.75, 0.25, 3},
                                                                 {fixed_step_nearest, 0.625, 0.5, 0.25, 2},
                                                                 {fixed_step_nearest, 0.0625, 0, 0, 0},
                                                                 {fixed_step, 0.5625, 0.5, 0.25, 2}})
    {
        SCOPED_TRACE(::testing::Message() << "policy " << std::to_underlying(policy) << ", duration " << duration);
        solver.reset(0, initial);
        solver.solve(system, duration, policy);
        EXPECT_EQ(solver.get_t(), stop);
        EXPECT_EQ(solver.get_last_dt(), last_dt);
        EXPECT_EQ(solver.get_nstep(), steps);
        EXPECT_EQ(solver.get_neval(), 2 * steps);
        EXPECT_EQ(solver.get_dt(), 0.25);
    }
}

TEST_F(FixedStepRules, SolvesContinueFromTheCurrentTime)
{
    solver.reset(10, initial);
    solver.solve(system, 0.375, endpoint::exact);
    solver.solve(system, 0.5);
    EXPECT_EQ(solver.get_t(), 10.875);
    EXPECT_EQ(solver.get_nstep(), 4u);
    EXPECT_EQ(solver.get_neval(), 8u);
}

TEST_F(FixedStepRules, InvalidTimesFailBeforeAnyEvaluation)
{
    using limits = std::numeric_limits<double>;
    for (const double value : {0., -1., limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW(solver.step(system, value), std::invalid_argument);
        EXPECT_THROW(solver.solve(system, value), std::invalid_argument);
    }
    EXPECT_EQ(solver.get_t(), 0);
    EXPECT_EQ(solver.get_neval(), 0u);
}

/* Periodic checks run inside a step. With them off, the next solve reports a state that step() left broken. */
TEST_F(FixedStepRules, IntegrityChecksFollowTheConfiguredInterval)
{
    initial.pos.z[0] = std::numeric_limits<double>::infinity();
    solver.reset(0, initial);
    solver.set_icheck(2);
    EXPECT_NO_THROW(solver.step(system));
    EXPECT_THROW(solver.step(system), std::runtime_error);
    EXPECT_EQ(solver.get_nstep(), 2u);

    solver.reset(0, initial);
    solver.set_icheck(0);
    EXPECT_NO_THROW(solver.step(system));
    EXPECT_THROW(solver.solve_steps(system, 1), std::runtime_error);
}

/* The force fails on the last step, long before the next periodic check or with those checks off. */
TEST_F(FixedStepRules, SolveRejectsANonFiniteFinalState)
{
    const auto fails_late = [this](double t, const ode::state<double> &state, ode::derivative<double> &out) {
        system(t, state, out);
        out.dvdt.x[0] = t < 0.5 ? 0 : std::numeric_limits<double>::quiet_NaN();
    };
    ode::ode_euler<double> euler(0.25);
    euler.initialize(0, initial);
    EXPECT_THROW(euler.solve_steps(fails_late, 3), std::runtime_error);

    euler.reset(0, initial);
    euler.set_icheck(0);
    EXPECT_THROW(euler.solve(fails_late, 0.75), std::runtime_error);
    EXPECT_EQ(euler.get_nstep(), 3u);
}

TYPED_TEST(OdeFixedTest, ExactEndpointRemovesAccumulatedRoundoff)
{
    for (const TypeParam target : {TypeParam{1}, TypeParam{3}, TypeParam{7}})
    {
        TestIntegrator<TypeParam> solver{TypeParam{1} / 100};
        solver.initialize(0, this->initial);
        TypeParam last{};
        auto accepted = [&] { last = solver.get_t(); };
        solver.solve(this->system, target, accepted, endpoint::exact);
        EXPECT_EQ(solver.get_t(), target);
        EXPECT_EQ(last, target);
    }
}

TYPED_TEST(OdeFixedTest, ExactEndpointAddsNoRoundoffStep)
{
    this->solver.set_dt(static_cast<TypeParam>(0.1));
    this->solver.solve(this->system, 1, endpoint::exact);
    EXPECT_EQ(this->solver.get_t(), 1);
    EXPECT_EQ(this->solver.get_nstep(), 10u);
}

TYPED_TEST(OdeFixedTest, NearestEndpointKeepsAccumulatedTime)
{
    TestIntegrator<TypeParam> solver{TypeParam{1} / 100};
    solver.initialize(0, this->initial);
    TypeParam expected{};
    auto accepted = [&] { expected += TypeParam{1} / 100; };
    solver.solve(this->system, 3, accepted, endpoint::fixed_step_nearest);
    EXPECT_EQ(solver.get_t(), expected);
    EXPECT_NE(solver.get_t(), 3);
}

TYPED_TEST(OdeFixedTest, RejectsTimesThatOverflowOrDoNotAdvance)
{
    using limits = std::numeric_limits<TypeParam>;
    for (const auto &[start, duration] : {std::pair{limits::max(), limits::max()}, {1, limits::epsilon() / 4}})
    {
        this->solver.reset(start, this->initial);
        EXPECT_THROW(this->solver.solve(this->system, duration), std::range_error);
        EXPECT_THROW(this->solver.step(this->system, duration), std::range_error);
        EXPECT_EQ(this->solver.get_neval(), 0u);
    }
}
} // namespace
