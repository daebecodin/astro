#include "core/ode/adaptive/ode_dopri_54.h"
#include "test_system.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;
template <math::floating_point real> class DoPri54Test : public ::testing::Test
{
  protected:
    ode::state<real> initial;
    ode::ode_dopri54<real> solver{1};
    const ode::testing::Oscillator oscillator{};

    void SetUp() override
    {
        initial.resize(1);
        initial.pos.x[0] = 1;
        solver.initialize(0, initial);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(DoPri54Test, Scalars);

TYPED_TEST(DoPri54Test, SeventhStageIsTheAcceptedEndpoint)
{
    using real = TypeParam;
    constexpr real times[] = {0, real{1} / 5, real{3} / 10, real{4} / 5, real{8} / 9, 1, 1};
    std::size_t calls = 0;
    real endpoint{};
    auto rhs = [&](real t, const auto &state, auto &out) {
        ASSERT_LT(calls, 7u);
        EXPECT_EQ(t, times[calls++]);
        endpoint = state.vel.z[0];
        out.drdt.set(0, {0, 0, 0});
        out.dvdt.set(0, {0, 0, t * t * t * t});
    };

    /* For v' = t⁴, the weights give v_high = 1/5 and v_high − v_low = 71/270000.
     * Set the normalized error to 1/32 so the next step should be 0.9 × 2.
     */
    this->solver.set_tolerances(real{32} * 71 / 270000, 0);
    this->solver.step(rhs);
    EXPECT_EQ(calls, 7u);
    EXPECT_EQ(this->solver.get_sol().vel.z[0], endpoint);
    EXPECT_NEAR(endpoint, 0.2, 8 * std::numeric_limits<real>::epsilon());
    EXPECT_NEAR(this->solver.get_dt(), 1.8, 1500 * std::numeric_limits<real>::epsilon());
}

/* These rules do not depend on the number type, so each one is checked once. */
using DoPri54Rules = DoPri54Test<double>;

TEST_F(DoPri54Rules, RejectedCandidateIsDiscarded)
{
    solver.set_max_retries(0);
    EXPECT_THROW(solver.step(oscillator), std::runtime_error);
    EXPECT_EQ(solver.get_t(), 0);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1);
    EXPECT_EQ(solver.get_sol().vel.x[0], 0);
    EXPECT_EQ(solver.get_nreject(), 1u);
    EXPECT_EQ(solver.get_neval(), 7u);

    solver.set_max_retries(10);
    solver.step(oscillator);
    EXPECT_EQ(solver.get_nstep(), 1u);
    EXPECT_EQ(solver.get_neval(), 7 * (1 + solver.get_nreject()));
    EXPECT_NEAR(solver.get_sol().pos.x[0], std::cos(solver.get_t()), 2e-6);
}

TEST_F(DoPri54Rules, LastStageFailureDoesNotPublishTrial)
{
    auto rhs = [&](double t, const auto &state, auto &out) {
        if (solver.get_neval() == 6)
        {
            throw std::runtime_error("Endpoint derivative failed");
        }
        oscillator(t, state, out);
    };
    EXPECT_THROW(solver.step(rhs), std::runtime_error);
    EXPECT_EQ(solver.get_neval(), 6u);
    EXPECT_EQ(solver.get_nstep(), 0u);
    EXPECT_EQ(solver.get_t(), 0);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1);
    EXPECT_EQ(solver.get_sol().vel.x[0], 0);
}

TEST_F(DoPri54Rules, UsesCurrentForceAtStartOfEachStep)
{
    double acceleration = 0;
    auto rhs = [&](double, const auto &state, auto &out) {
        out.drdt = state.vel;
        out.dvdt.set(0, {acceleration, 0, 0});
    };
    solver.step(rhs, 1);
    acceleration = 2;
    solver.step(rhs, 1);
    EXPECT_EQ(solver.get_t(), 2);
    EXPECT_NEAR(solver.get_sol().vel.x[0], 2, 8 * std::numeric_limits<double>::epsilon());
    EXPECT_NEAR(solver.get_sol().pos.x[0], 2, 8 * std::numeric_limits<double>::epsilon());
}
} // namespace
