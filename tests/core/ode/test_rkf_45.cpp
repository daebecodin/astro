/* Check Fehlberg stages, error control and fifth-order convergence. */
#include "core/ode/adaptive/ode_rkf_45.h"
#include "test_system.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;
template <math::floating_point real> class RKF45Test : public ::testing::Test
{
  protected:
    ode::state<real> initial;
    ode::ode_rkf45<real> solver{1};
    const ode::testing::Oscillator oscillator{};

    void SetUp() override
    {
        initial.resize(1);
        initial.pos.x[0] = 1;
        solver.initialize(0, initial);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(RKF45Test, Scalars);

TYPED_TEST(RKF45Test, StageTimesAndFifthOrderWeights)
{
    using real = TypeParam;
    constexpr real times[] = {0, 0.25, 0.375, real{12} / 13, 1, 0.5};
    std::size_t calls = 0;
    auto rhs = [&](real t, const auto &state, auto &out) {
        ASSERT_LT(calls, 6u);
        EXPECT_EQ(t, times[calls++]);
        out.drdt = state.vel;
        out.dvdt.set(0, {0, 0, t * t * t * t});
    };
    this->solver.set_tolerances(1, 0);
    this->solver.step(rhs);
    EXPECT_EQ(calls, 6u);
    /* Integrating z'' = t⁴ gives v_z(1) = 1/5. The fourth-order weights miss this. */
    EXPECT_NEAR(this->solver.get_sol().vel.z[0], 0.2, 8 * std::numeric_limits<real>::epsilon());
}

/* These rules do not depend on the number type, so each one is checked once. */
using RKF45Rules = RKF45Test<double>;

TEST_F(RKF45Rules, LastParticleVelocityControlsTheNextStep)
{
    initial.resize(2);
    solver.initialize(0, initial);
    /* For y' = t⁴ over [0, 1], the estimates differ by 1/2080.
     * Choosing atol = 32/2080 gives E = 1/32 and dt_next = 0.9 × 2.
     */
    solver.set_tolerances(32. / 2080, 0);
    auto rhs = [](double t, const auto &state, auto &out) {
        out.drdt = state.pos;
        out.drdt.x[0] = 0;
        out.dvdt = out.drdt;
        out.dvdt.z[1] = t * t * t * t;
    };
    solver.step(rhs);
    EXPECT_NEAR(solver.get_dt(), 1.8, 1000 * std::numeric_limits<double>::epsilon());
}

TEST_F(RKF45Rules, RejectionPreservesInitialStateAndResetClearsCounters)
{
    solver.set_max_retries(0);
    EXPECT_THROW(solver.step(oscillator), std::runtime_error);
    EXPECT_EQ(solver.get_t(), 0);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1);
    EXPECT_EQ(solver.get_sol().vel.x[0], 0);
    EXPECT_EQ(solver.get_neval(), 6u);
    EXPECT_EQ(solver.get_nreject(), 1u);
    solver.reset(2, initial);
    EXPECT_EQ(solver.get_nreject(), 0u);
    EXPECT_EQ(solver.get_neval(), 0u);
    EXPECT_EQ(solver.get_max_retries(), 0u);
}

TEST_F(RKF45Rules, FailedStageCanBeRetried)
{
    auto rhs = [&](double t, const auto &state, auto &out) {
        if (solver.get_neval() == 3)
        {
            throw std::runtime_error("Stage failed");
        }
        oscillator(t, state, out);
    };
    EXPECT_THROW(solver.step(rhs), std::runtime_error);
    EXPECT_EQ(solver.get_neval(), 3u);
    EXPECT_EQ(solver.get_t(), 0);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1);
    solver.step(oscillator);
    EXPECT_GT(solver.get_nreject(), 0u);
    EXPECT_EQ(solver.get_nstep(), 1u);
    EXPECT_EQ(solver.get_neval(), 3 + 6 * (1 + solver.get_nreject()));
    EXPECT_NEAR(solver.get_sol().pos.x[0], std::cos(solver.get_t()), 2e-6);
}

TEST_F(RKF45Rules, ZeroErrorGrowsStepAndWorkspaceResizes)
{
    solver.step(oscillator, 0.125);
    ode::state<double> stationary;
    stationary.resize(3);
    solver.initialize(0, stationary);
    solver.set_dt(0.125);
    solver.set_dt_max(0.5);
    auto zero = [](double, const auto &state, auto &out) {
        ASSERT_EQ(out.size(), 3u);
        out.drdt = state.vel;
        out.dvdt = state.pos;
    };
    solver.step(zero);
    EXPECT_EQ(solver.get_t(), 0.125);
    EXPECT_EQ(solver.get_dt(), 0.5);
    EXPECT_EQ(solver.get_neval(), 6u);
    EXPECT_EQ(solver.get_sol().pos.z[2], 0);
}
} // namespace
