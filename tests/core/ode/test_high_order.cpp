#include "core/ode/ode.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <functional>
#include <gtest/gtest.h>
#include <stdexcept>

namespace
{
using namespace astro;
using fixed_type = ode::fixed<float>;
using embedded = ode::embedded<double>;
static_assert(std::same_as<fixed_type::euler, ode::ode_euler<float>>);
static_assert(std::same_as<fixed_type::euler_cromer, ode::ode_euler_cromer<float>>);
static_assert(std::same_as<fixed_type::leapfrog, ode::ode_leapfrog<float>>);
static_assert(std::same_as<fixed_type::rk4, ode::ode_rk4<float>>);
static_assert(std::same_as<fixed_type::adams_bashforth, ode::ode_adams_bashforth<float>>);
static_assert(std::same_as<fixed_type::whfast, ode::ode_whfast<float>>);
static_assert(std::same_as<embedded::rkf45, ode::ode_rkf45<double>>);
static_assert(std::same_as<embedded::dopri54, ode::ode_dopri54<double>>);
static_assert(std::same_as<embedded::rkf78, ode::ode_rkf78<double>>);
static_assert(std::same_as<embedded::vern65, ode::ode_vern65<double>>);
static_assert(std::same_as<embedded::vern98, ode::ode_vern98<double>>);

/** Integrating t^p from zero to one gives 1/(p+1). Hold h fixed to isolate the order. */
template <class Solver> double global_error(double dt, int p)
{
    ode::state<double> initial;
    initial.resize(1);
    Solver solver(dt);
    solver.initialize(0, initial);
    solver.set_dt_bounds(dt, dt);
    solver.set_tolerances(1, 0);
    auto rhs = [p](double t, const auto &, auto &out) {
        out.drdt.set(0, {0, 0, 0});
        out.dvdt.set(0, {0, std::pow(t, p), 0});
    };
    solver.solve(rhs, 1);
    return std::abs(solver.get_sol().vel.y[0] - 1.0 / (p + 1));
}

TEST(HighOrderTest, RKF78EighthOrderConvergence)
{
    const auto error = global_error<embedded::rkf78>;
    EXPECT_NEAR(error(0.5, 8) / error(0.25, 8), 256, 1);
}

TEST(HighOrderTest, Vern65SixthOrderConvergence)
{
    const auto error = global_error<embedded::vern65>;
    EXPECT_NEAR(error(0.5, 6) / error(0.25, 6), 64, 1);
}

/// A mistyped digit breaks one of these sums. Each stage reaches its own time, and both results a full step.
TEST(HighOrderTest, EveryTableAddsUp)
{
    const auto check = [](const char *name, const auto &table) {
        SCOPED_TRACE(name);
        const auto sum = [](const auto &weights) { return std::ranges::fold_left(weights, 0.0, std::plus{}); };
        constexpr double rounding = 1e-12;
        for (std::size_t stage = 0; stage < table.c.size(); ++stage)
        {
            EXPECT_NEAR(sum(table.a[stage]), table.c[stage], rounding) << stage;
        }
        EXPECT_NEAR(sum(table.b_high), 1, rounding);
        EXPECT_NEAR(sum(table.b_low), 1, rounding);
    };
    using namespace ode::coefficients;
    check("RKF45", rkf45<double>::tableau);
    check("DoPri54", dopri54<double>::tableau);
    check("RKF78", rkf78<double>::tableau);
    check("Vern65", vern65<double>::tableau);
    check("Vern98", vern98<double>::tableau);
}

TEST(HighOrderTest, Vern98NinthOrderConvergence)
{
    const auto error = global_error<embedded::vern98>;
    EXPECT_NEAR(error(1, 9) / error(0.5, 9), 512, 1);
}

template <math::floating_point real> class HighOrderStepTest : public ::testing::Test
{
  protected:
    void check_step(auto &solver, const auto &times, bool endpoint_stage)
    {
        ode::state<real> initial;
        initial.resize(1);
        initial.pos.x[0] = 1;
        solver.initialize(0, initial);
        std::size_t calls = 0;
        real last_x{};
        auto oscillator = [&](real t, const auto &state, auto &out) {
            ASSERT_LT(calls, std::size(times));
            EXPECT_EQ(t, times[calls++]);
            last_x = state.pos.x[0];
            out.drdt = state.vel;
            out.dvdt.set(0, {-last_x, 0, 0});
        };

        solver.set_tolerances(real{1e-8}, 0);
        solver.set_max_retries(0);
        EXPECT_THROW(solver.step(oscillator), std::runtime_error);
        EXPECT_EQ(solver.get_nreject(), 1u);
        EXPECT_EQ(solver.get_t(), 0);
        EXPECT_EQ(solver.get_sol().pos.x[0], 1);
        EXPECT_EQ(solver.get_sol().vel.x[0], 0);

        calls = 0;
        solver.set_tolerances(1, 0);
        solver.step(oscillator, 1);
        EXPECT_EQ(solver.get_neval(), 2 * std::size(times));
        EXPECT_EQ(solver.get_nstep(), 1u);
        EXPECT_NEAR(solver.get_sol().pos.x[0], std::cos(1.), 2e-5);
        if (endpoint_stage)
        {
            EXPECT_EQ(solver.get_sol().pos.x[0], last_x);
        }
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(HighOrderStepTest, Scalars);

TYPED_TEST(HighOrderStepTest, RKF78StagesAndRejection)
{
    using real = TypeParam;
    constexpr real times[] = {0,
                              real{2} / 27,
                              real{1} / 9,
                              real{1} / 6,
                              real{5} / 12,
                              real{1} / 2,
                              real{5} / 6,
                              real{1} / 6,
                              real{2} / 3,
                              real{1} / 3,
                              1,
                              0,
                              1};
    ode::ode_rkf78<real> solver(1);
    this->check_step(solver, times, false);
}

TYPED_TEST(HighOrderStepTest, Vern65StagesAndRejection)
{
    using real = TypeParam;
    constexpr real times[] = {0, real{0.06}, real{1439} / 15000, real{0.1439}, real{0.4973}, real{0.9725}, real{0.9995},
                              1, 1};
    ode::ode_vern65<real> solver(1);
    this->check_step(solver, times, true);
}

TYPED_TEST(HighOrderStepTest, Vern98StagesAndRejection)
{
    using real = TypeParam;
    /* Some of the stage times have no short form, so they come from the table. */
    std::array<real, 16> times;
    std::ranges::transform(ode::coefficients::vern98<real>::tableau.c, times.begin(),
                           [](auto time) { return static_cast<real>(time); });
    ode::ode_vern98<real> solver(1);
    this->check_step(solver, times, false);
}
} // namespace
