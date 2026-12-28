/* Verify initialization, ownership, reset and validation. */
#include "test_integrator.h"
#include "test_system.h"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;
using ode::testing::TestIntegrator;
using ode::testing::TestSystem;

using state = ode::state<double>;
using Output = ode::derivative<double>;
static_assert(ode::ode_function<const TestSystem<double>, double>);
static_assert(ode::ode_function<void(double, const state &, Output &), double>);
static_assert(!ode::ode_function<void(double, state &, Output &), double>);
static_assert(!ode::ode_function<int(double, const state &, Output &), double>);
static_assert(!ode::ode_function<void(const state &, Output &), double>);

/* Start each case with two particles and an uninitialized solver. No rule here depends on the number type. */
class OdeBaseTest : public ::testing::Test
{
  protected:
    TestIntegrator<double> solver{0.25};
    const TestSystem<double> system{};
    state initial;

    void SetUp() override
    {
        initial.resize(2);
        initial.pos.x = {1, 2};
        initial.vel.y = {3, 4};
    }
};

TEST_F(OdeBaseTest, NewSolversHaveSettingsButNoState)
{
    EXPECT_FALSE(solver.is_initialized());
    EXPECT_EQ(solver.get_method(), "TestIntegrator");
    EXPECT_EQ(solver.get_name(), "Test");
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nstep(), 0u);
    EXPECT_EQ(solver.get_neval(), 0u);
    EXPECT_THROW(solver.step(system), std::logic_error);
    EXPECT_THROW(solver.solve_steps(system, 1), std::logic_error);
    EXPECT_THROW(solver.solve(system, 1), std::logic_error);
}

/// Neither the caller's state nor another solver can change the state of an initialized solver.
TEST_F(OdeBaseTest, InitializedSolversOwnTheirState)
{
    TestIntegrator<double> other{0.5};
    solver.initialize(5, initial);
    other.initialize(5, initial);
    initial.pos.x[0] = 100;
    initial.vel.y[1] = 200;
    solver.step(system);
    EXPECT_TRUE(other.is_initialized());
    EXPECT_EQ(other.get_t(), 5);
    EXPECT_EQ(other.get_neval(), 0u);
    ASSERT_EQ(other.get_size(), 2u);
    const auto &[pos, vel] = other.get_sol();
    EXPECT_EQ(pos.x[0], 1);
    EXPECT_EQ(vel.y[1], 4);
    EXPECT_NE(pos.x.data(), solver.get_sol().pos.x.data());
}

TEST_F(OdeBaseTest, ResetReplacesTheStateAndKeepsTheSettings)
{
    solver.initialize(0, initial);
    solver.set_dt(0.5);
    solver.set_icheck(3);
    solver.set_name("Orbit");
    solver.step(system);
    ASSERT_EQ(solver.get_neval(), 2u);
    initial.pos.x[0] = 9;
    solver.reset(3, initial);
    EXPECT_EQ(solver.get_t(), 3);
    EXPECT_EQ(solver.get_sol().pos.x[0], 9);
    EXPECT_EQ(solver.get_neval(), 0u);
    EXPECT_EQ(solver.get_nstep(), 0u);
    EXPECT_EQ(solver.get_dt(), 0.5);
    EXPECT_EQ(solver.get_icheck(), 3u);
    EXPECT_EQ(solver.get_name(), "Orbit");
}

TEST_F(OdeBaseTest, RejectsInvalidDimensions)
{
    solver.initialize(2, initial);
    initial.vel.resize(1);
    EXPECT_THROW(solver.initialize(0, initial), std::invalid_argument);
    initial.vel.resize(2);
    initial.pos.z.clear();
    EXPECT_THROW(solver.reset(0, initial), std::invalid_argument);
    EXPECT_EQ(solver.get_t(), 2);
    EXPECT_TRUE(solver.get_sol().valid_size());
}

TEST_F(OdeBaseTest, RejectsInvalidStartTimesAndTimesteps)
{
    using limits = std::numeric_limits<double>;
    for (const double time : {limits::infinity(), -limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW(solver.initialize(time, initial), std::invalid_argument);
    }
    for (const double dt : {0., -1., limits::infinity(), limits::quiet_NaN()})
    {
        EXPECT_THROW((void)TestIntegrator<double>{dt}, std::invalid_argument);
        EXPECT_THROW(solver.set_dt(dt), std::invalid_argument);
    }
    EXPECT_FALSE(solver.is_initialized());
    EXPECT_EQ(solver.get_dt(), 0.25);
}

TEST_F(OdeBaseTest, RejectsNonFiniteSolution)
{
    initial.vel.z[1] = std::numeric_limits<double>::quiet_NaN();
    solver.initialize(0, initial);
    solver.set_icheck(0);
    EXPECT_THROW(solver.solve(system, 1), std::runtime_error);
    EXPECT_THROW(solver.solve_steps(system, 1), std::runtime_error);
    EXPECT_EQ(solver.get_neval(), 0u);
}
} // namespace
