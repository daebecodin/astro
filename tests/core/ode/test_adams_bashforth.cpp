/* Check AB4 startup, history, restart and fourth-order accuracy. */
#include "core/ode/fixed/ode_adams_bashforth.h"
#include "test_system.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;

/* The number type does not matter here, so every rule is checked in double. */
class AdamsBashforthTest : public ::testing::Test
{
  protected:
    ode::state<double> initial;
    ode::ode_adams_bashforth<double> solver{0.25};
    const ode::testing::Oscillator oscillator{};

    void SetUp() override
    {
        initial.resize(1);
        initial.pos.x[0] = 1;
        solver.initialize(0, initial);
    }

    static void quadratic_acceleration(double t, const ode::state<double> &state, ode::derivative<double> &out)
    {
        auto &[drdt, dvdt] = out;
        drdt = state.vel;
        dvdt.set(0, {0, 12 * t * t, -12 * t * t});
    }

    void expect_polynomial_solution()
    {
        const auto &[pos, vel] = solver.get_sol();
        const auto tolerance = 256 * std::numeric_limits<double>::epsilon();
        EXPECT_NEAR(pos.y[0], 16, tolerance);
        EXPECT_NEAR(vel.y[0], 32, tolerance);
        EXPECT_NEAR(pos.z[0], -16, tolerance);
        EXPECT_NEAR(vel.z[0], -32, tolerance);
    }

    void reset_pair()
    {
        initial.resize(2);
        initial.pos.x[1] = -1;
        solver.reset(0, initial);
    }

    void expect_failed_steps()
    {
        auto fail = [](double, const auto &, auto &) { throw std::runtime_error("Evaluation failed"); };
        EXPECT_THROW(solver.step(fail), std::runtime_error);
        EXPECT_THROW(solver.step(fail, 0.125), std::runtime_error);
        EXPECT_EQ(solver.get_t(), 1);
        EXPECT_EQ(solver.get_nstep(), 4u);
    }

    void expect_same_solution(const ode::ode_adams_bashforth<double> &reference)
    {
        const auto &[ref_pos, ref_vel] = reference.get_sol();
        const auto &[sol_pos, sol_vel] = solver.get_sol();
        EXPECT_EQ(sol_pos.x, ref_pos.x);
        EXPECT_EQ(sol_vel.x, ref_vel.x);
    }
};

TEST_F(AdamsBashforthTest, ReusesHistoryAcrossSolveCalls)
{
    solver.solve_steps(quadratic_acceleration, 3);
    EXPECT_EQ(solver.get_neval(), 12u);
    solver.solve_steps(quadratic_acceleration, 5);
    EXPECT_EQ(solver.get_neval(), 17u);
    EXPECT_EQ(solver.get_nstep(), 8u);
    EXPECT_EQ(solver.get_t(), 2);
    expect_polynomial_solution();
}

TEST_F(AdamsBashforthTest, ShortenedEndpointAndReturnRestartHistory)
{
    solver.solve(oscillator, 1.125, ode::endpoint::exact);
    EXPECT_EQ(solver.get_t(), 1.125);
    EXPECT_EQ(solver.get_neval(), 17u);
    solver.solve_steps(oscillator, 4);
    EXPECT_EQ(solver.get_neval(), 30u);
    EXPECT_EQ(solver.get_t(), 2.125);
}

TEST_F(AdamsBashforthTest, ResetRebuildsHistoryForNewParticleCount)
{
    solver.solve_steps(oscillator, 5);
    reset_pair();
    solver.solve_steps(oscillator, 4);
    EXPECT_EQ(solver.get_neval(), 13u);
    const auto &state = solver.get_sol();
    EXPECT_NEAR(state.pos.x[1], -std::cos(1.0), 0.001);
    EXPECT_EQ(state.pos.x[1], -state.pos.x[0]);
}

TEST_F(AdamsBashforthTest, FailedStepsPreservePreviousHistory)
{
    solver.solve_steps(oscillator, 4);
    auto reference = solver;
    expect_failed_steps();
    solver.step(oscillator);
    reference.step(oscillator);
    EXPECT_EQ(solver.get_neval(), 14u);
    expect_same_solution(reference);
}
} // namespace
