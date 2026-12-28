/* Check the two first-order methods. They differ only in the velocity that moves the particles. */
#include "core/ode/ode.h"
#include "math/vector/vec_arithmetic.h"
#include "test_system.h"

#include <gtest/gtest.h>

namespace
{
using namespace astro;

/// Forward Euler moves with the old velocity, and Euler-Cromer with the updated one.
TEST(Euler, EachMethodUsesItsOwnVelocityAndOneEvaluation)
{
    const auto check = [](auto solver, double position) {
        SCOPED_TRACE(solver.get_name());
        ode::state<double> initial;
        initial.resize(1);
        initial.pos.x[0] = 1;
        initial.vel.x[0] = 2;
        solver.initialize(4, initial);
        auto time_acceleration = [](double t, const auto &state, auto &out) {
            out.drdt = state.vel;
            out.dvdt.set(0, {t, 0, 0});
        };
        solver.solve(time_acceleration, 0.25, ode::endpoint::exact);
        EXPECT_EQ(solver.get_sol().pos.x[0], position);
        EXPECT_EQ(solver.get_sol().vel.x[0], 3);
        EXPECT_EQ(solver.get_t(), 4.25);
        EXPECT_EQ(solver.get_dt(), 0.5);
        EXPECT_EQ(solver.get_neval(), 1u);
        EXPECT_EQ(solver.get_nstep(), 1u);
        EXPECT_EQ(initial.vel.x[0], 2);
    };
    check(ode::ode_euler<>(0.5), 1.5);
    check(ode::ode_euler_cromer<>(0.5), 1.75);
}

TEST(EulerCromer, UpdatesEveryParticleAndAxis)
{
    ode::state<double> initial;
    initial.resize(2);
    initial.pos.x[0] = 1;
    initial.vel.set(1, {1, 2, 3});
    ode::ode_euler_cromer<> solver(0.25);
    solver.initialize(0, initial);
    auto constant = [](double, const auto &state, auto &out) {
        out.drdt = state.vel;
        out.dvdt.set(0, {4, 0, 0});
        out.dvdt.set(1, {-4, 8, 12});
    };
    solver.solve_steps(constant, 2);
    const auto &[pos, vel] = solver.get_sol();
    EXPECT_EQ(pos.at(0), (vec3<double>{1.75, 0, 0}));
    EXPECT_EQ(pos.at(1), (vec3<double>{-0.25, 2.5, 3.75}));
    EXPECT_EQ(vel.at(1), (vec3<double>{-1, 6, 9}));
}

TEST(EulerCromer, OscillatorEnergyRemainsBounded)
{
    ode::state<double> initial;
    initial.resize(1);
    initial.pos.x[0] = 1;
    ode::ode_euler_cromer<> solver(0.0625);
    solver.initialize(0, initial);
    const ode::testing::Oscillator oscillator{};
    for (int i = 0; i < 4096; ++i)
    {
        solver.step(oscillator);
        const double x = solver.get_sol().pos.x[0], v = solver.get_sol().vel.x[0];
        /* Energy oscillates around 1/2 for this stable step size. */
        ASSERT_NEAR((x * x + v * v) / 2, 0.5, 0.02);
    }
}
} // namespace
