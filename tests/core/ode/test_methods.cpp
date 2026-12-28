/* Check the rules that several integrators share: their order of accuracy and the reuse of their storage. */
#include "core/ode/ode.h"
#include "test_system.h"

#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>
#include <utility>

namespace
{
using namespace astro;
using ode::testing::Oscillator;

/** Distance from the exact solution of the oscillator after equal steps. */
template <class Solver, math::floating_point real> double oscillator_error(real duration, std::size_t steps)
{
    ode::state<real> initial;
    initial.resize(1);
    initial.pos.x[0] = 1;
    const real dt = duration / static_cast<real>(steps);
    Solver solver(dt);
    solver.initialize(0, initial);
    /* A fixed spacing isolates the order of the accepted solution. */
    if constexpr (requires { solver.set_dt_bounds(dt, dt); })
    {
        solver.set_dt_bounds(dt, dt);
        solver.set_tolerances(1, 0);
    }
    const Oscillator oscillator{};
    solver.solve_steps(oscillator, steps);
    const auto &[pos, vel] = solver.get_sol();
    return std::hypot(pos.x[0] - std::cos(double{duration}), vel.x[0] + std::sin(double{duration}));
}

/** Halving the step must divide the error by about 2^order. */
template <class Solver, math::floating_point real>
void expect_error_ratio(real duration, std::size_t steps, double low, double high)
{
    const double ratio = oscillator_error<Solver>(duration, steps) / oscillator_error<Solver>(duration, 2 * steps);
    SCOPED_TRACE(Solver(1).get_name());
    EXPECT_GT(ratio, low);
    EXPECT_LT(ratio, high);
}

template <class real> class MethodsTest : public ::testing::Test
{
};
using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(MethodsTest, Scalars);

TYPED_TEST(MethodsTest, ErrorsFallAtTheOrderOfTheMethod)
{
    using fixed = ode::fixed<TypeParam>;
    using embedded = ode::embedded<TypeParam>;
    constexpr TypeParam one = 1, three = 3, four = 4;
    expect_error_ratio<typename fixed::euler>(one, 64, 1.95, 2.05);
    expect_error_ratio<typename fixed::euler_cromer>(one, 64, 1.95, 2.05);
    expect_error_ratio<typename fixed::leapfrog>(one, 16, 3.9, 4.1);
    expect_error_ratio<typename fixed::rk4>(one, 4, 15, 17);
    expect_error_ratio<typename fixed::adams_bashforth>(four, 32, 14, 18);
    expect_error_ratio<typename embedded::rkf45>(four, 8, 24, 40);
    expect_error_ratio<typename embedded::dopri54>(three, 4, 24, 40);
}

/// A solver keeps one derivative buffer between steps and replaces it only when the particle count changes.
TEST(Methods, OneStageMethodsReuseTheirStorage)
{
    const auto check = [](auto solver) {
        SCOPED_TRACE(solver.get_name());
        for (const std::size_t n : {1u, 5u, 2u})
        {
            ode::state<double> initial;
            initial.resize(n);
            initial.vel.y.assign(n, 2);
            solver.reset(0, initial);
            ode::testing::CheckedStage<double> rhs{n};
            solver.solve_steps(rhs, 3);
            EXPECT_EQ(solver.get_sol().pos.y.back(), 1.5);
        }
    };
    check(ode::ode_euler<>(0.25));
    check(ode::ode_euler_cromer<>(0.25));
    check(ode::ode_leapfrog<>(0.25));
}

/// A slope with missing components is rejected before the solver reads it. The next step repairs the buffer.
TEST(Methods, MalformedSlopesAreRejectedAndRepaired)
{
    const auto check = []<template <class> class Solver, class real>(Solver<real> solver) {
        SCOPED_TRACE(solver.get_name());
        ode::state<real> initial;
        initial.resize(2);
        initial.vel.y.assign(2, 2);
        solver.initialize(0, initial);
        const ode::testing::TestSystem<real> system;
        /* Adams-Bashforth uses its own formula only after three starting steps. */
        solver.solve_steps(system, 3);
        const real time = solver.get_t();
        /* Only the first evaluation is wrong, so a check of the later ones does not help. */
        auto malformed = [&, first = true](real t, const auto &state, auto &out) mutable {
            out.resize(state.size());
            system(t, state, out);
            if (std::exchange(first, false))
            {
                out.dvdt.z.clear();
            }
        };
        EXPECT_THROW(solver.step(malformed), std::invalid_argument);
        EXPECT_EQ(solver.get_t(), time);
        solver.step(system);
        EXPECT_FLOAT_EQ(solver.get_sol().pos.y.back(), 2 * solver.get_t());
    };
    check(ode::ode_euler<double>(0.25));
    check(ode::ode_euler_cromer<double>(0.25));
    check(ode::ode_leapfrog<double>(0.25));
    check(ode::ode_rk4<double>(0.25));
    check(ode::ode_adams_bashforth<double>(0.25));
    check(ode::ode_dopri54<double>(0.25));
    /* In single precision Vern65 adds its slopes in double precision, which is separate code. */
    check(ode::ode_vern65<float>(0.25f));
    check(ode::ode_gr15<double>(0.25));
}
} // namespace
