/* Check classical RK4 stages, convergence and recovery. */
#include "core/ode/ode.h"
#include "test_system.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;

/* The number type does not matter here, so every rule is checked in double. */
class RK4Test : public ::testing::Test
{
  protected:
    ode::state<double> initial;
    ode::ode_rk4<double> solver{1};
    const ode::testing::Oscillator oscillator{};

    void SetUp() override
    {
        initial.resize(1);
        initial.pos.x[0] = 1;
        solver.initialize(2, initial);
    }

    void check_stage(int calls, double t, const ode::state<double> &state)
    {
        const double times[] = {2, 2.25, 2.25, 2.5};
        const double positions[] = {1, 1, 0.9375, 0.875};
        const double velocities[] = {0, -0.25, -0.25, -0.46875};
        ASSERT_LT(calls, 4);
        EXPECT_EQ(t, times[calls]);
        const auto &[pos, vel] = state;
        EXPECT_EQ(pos.x[0], positions[calls]);
        EXPECT_EQ(vel.x[0], velocities[calls]);
    }

    auto checked_stages(int &calls)
    {
        return [this, &calls](double t, const auto &state, auto &out) {
            ASSERT_NO_FATAL_FAILURE(check_stage(calls++, t, state));
            oscillator(t, state, out);
        };
    }

    void expect_before_retry()
    {
        const auto &[sol_pos, sol_vel] = solver.get_sol();
        EXPECT_EQ(sol_pos.x[0], 1);
        EXPECT_EQ(sol_vel.x[0], 0);
        EXPECT_EQ(solver.get_t(), 2);
        EXPECT_EQ(solver.get_nstep(), 0u);
        EXPECT_EQ(solver.get_neval(), 3u);
    }

    void expect_after_retry()
    {
        const auto &[sol_pos, sol_vel] = solver.get_sol();
        const auto tolerance = 4 * std::numeric_limits<double>::epsilon();
        EXPECT_NEAR(sol_pos.x[0], 13.0 / 24, tolerance);
        EXPECT_NEAR(sol_vel.x[0], -5.0 / 6, tolerance);
        EXPECT_EQ(solver.get_t(), 3);
        EXPECT_EQ(solver.get_nstep(), 1u);
        EXPECT_EQ(solver.get_neval(), 7u);
    }

    static void linear_acceleration(double t, const ode::state<double> &state, ode::derivative<double> &out)
    {
        ASSERT_EQ(out.size(), 2u);
        auto &[drdt, dvdt] = out;
        drdt = state.vel;
        dvdt.set(0, {0, 0, 0});
        dvdt.set(1, {0, 6 * t, -6 * t});
    }

    void expect_second_particle()
    {
        const auto &[pos, vel] = solver.get_sol();
        const auto tolerance = 8 * std::numeric_limits<double>::epsilon();
        EXPECT_NEAR(pos.y[1], 1, tolerance);
        EXPECT_NEAR(pos.z[1], -1, tolerance);
        EXPECT_NEAR(vel.y[1], 3, tolerance);
        EXPECT_NEAR(vel.z[1], -3, tolerance);
    }
};

TEST_F(RK4Test, ExactEndpointUsesShortenedStepForEveryStage)
{
    int calls = 0;
    auto rhs = checked_stages(calls);
    solver.solve(rhs, 0.5, ode::endpoint::exact);
    EXPECT_EQ(calls, 4);
    EXPECT_EQ(solver.get_t(), 2.5);
    EXPECT_EQ(solver.get_nstep(), 1u);
    EXPECT_EQ(solver.get_neval(), 4u);
}

TEST_F(RK4Test, FailedFourthStageAllowsRetry)
{
    auto rhs = [this, calls = 0](double t, const auto &state, auto &out) mutable {
        if (++calls == 4)
        {
            throw std::runtime_error("Fourth stage failed");
        }
        oscillator(t, state, out);
    };
    EXPECT_THROW(solver.step(rhs), std::runtime_error);
    expect_before_retry();

    solver.step(rhs);
    expect_after_retry();
}

TEST_F(RK4Test, ResizesStagesAfterReset)
{
    solver.step(oscillator);
    initial.resize(2);
    solver.reset(0, initial);
    solver.step(linear_acceleration);
    expect_second_particle();
}
} // namespace
