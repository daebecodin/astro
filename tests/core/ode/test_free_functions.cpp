/* Check public operations found by argument-dependent lookup. */
#include "core/ode/fixed/ode_euler.h"
#include "math/vector/vec_arithmetic.h"
#include "test_system.h"

#include <gtest/gtest.h>

#include <limits>
#include <stdexcept>

namespace
{
using namespace astro;
template <typename real> class FreeFunctionsTest : public ::testing::Test
{
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(FreeFunctionsTest, Scalars);

/// The scale may be any number type, such as an int for float storage, and it may be negative.
TYPED_TEST(FreeFunctionsTest, AddScaledUpdatesEveryComponent)
{
    using vector = vec3<TypeParam>;
    ode::state<TypeParam> state;
    ode::derivative<TypeParam> slope;
    state.resize(2);
    slope.resize(2);
    state.pos.set(1, {4, 5, 6});
    state.vel.set(1, {7, 8, 9});
    slope.drdt.set(1, {2, 4, 6});
    slope.dvdt.set(1, {-2, -4, -6});
    add_scaled(state, slope, -0.5);
    EXPECT_EQ(state.pos.at(0), vector{});
    EXPECT_EQ(state.pos.at(1), (vector{3, 3, 3}));
    EXPECT_EQ(state.vel.at(1), (vector{8, 10, 12}));
    EXPECT_EQ(slope.dvdt.at(1), (vector{-2, -4, -6}));
    ode::add_scaled(state.vel, slope.dvdt, 2);
    EXPECT_EQ(state.vel.at(1), (vector{4, 2, 0}));
}

TYPED_TEST(FreeFunctionsTest, AddScaledRejectsMismatchedStorageBeforeWriting)
{
    ode::state<TypeParam> state;
    state.resize(2);
    const auto reject = [&](auto change) {
        ode::derivative<TypeParam> slope;
        slope.resize(2);
        slope.drdt.x[0] = slope.dvdt.x[0] = 1;
        change(slope);
        EXPECT_THROW(add_scaled(state, slope, 1), std::invalid_argument);
        EXPECT_THROW(ode::add_scaled(state.vel, slope.dvdt, 1), std::invalid_argument);
        EXPECT_EQ(state.pos.x[0], 0);
        EXPECT_EQ(state.vel.x[0], 0);
    };
    reject([](auto &slope) { slope.resize(1); });
    reject([](auto &slope) { slope.dvdt.resize(3); });
    reject([](auto &slope) { slope.dvdt.z.clear(); });
}

TYPED_TEST(FreeFunctionsTest, FreeAndMemberSolvesShareTheSameClockAndCounters)
{
    ode::ode_euler<TypeParam> solver(0.25);
    const ode::testing::TestSystem<TypeParam> system;
    EXPECT_NO_THROW(solve_steps(solver, system, 0));
    EXPECT_THROW(solve(solver, system, 1), std::logic_error);

    ode::state<TypeParam> initial;
    initial.resize(1);
    initial.vel.x[0] = 2;
    solver.initialize(0, initial);
    solver.set_icheck(2);
    solve(solver, system, 1);
    EXPECT_TRUE(should_check_integrity(solver));
    solve_steps(solver, system, 1);
    EXPECT_FALSE(should_check_integrity(solver));
    solver.solve_steps(system, 1);
    ode::solve(solver, system, 0.125, ode::endpoint::exact);
    EXPECT_EQ(solver.get_t(), 1.625);
    EXPECT_EQ(solver.get_dt(), 0.25);
    EXPECT_EQ(solver.get_nstep(), 7u);
    EXPECT_EQ(solver.get_neval(), 7u);
    EXPECT_EQ(solver.get_sol().pos.x[0], 3.25);
}

TEST(FreeFunctions, ChecksAllComponentLengthsBeforeReading)
{
    ode::state<double> state;
    state.resize(1);
    auto &[pos, vel] = state;
    EXPECT_TRUE(valid_size(state));
    EXPECT_TRUE(valid_index(pos, 0));
    EXPECT_FALSE(valid_index(pos, 1));

    pos.z.clear();
    EXPECT_FALSE(equal_dimensions(pos));
    EXPECT_FALSE(valid_index(pos, 0));
    EXPECT_FALSE(valid_size(state));
    EXPECT_THROW(check_sol_integrity(state), std::logic_error);

    pos.resize(1);
    vel.y[0] = std::numeric_limits<double>::infinity();
    EXPECT_TRUE(valid_size(state));
    EXPECT_THROW(check_sol_integrity(state), std::runtime_error);
}
} // namespace
