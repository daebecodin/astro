#include "core/ode/ode.h"
#include "core/simulation/simulation.h"

#include <cmath>
#include <gtest/gtest.h>
#include <limits>

namespace
{
using namespace astro;
using adaptive_type = ode::adaptive<double>;
static_assert(std::same_as<adaptive_type::rkf45, ode::ode_rkf45<double>>);
static_assert(std::same_as<adaptive_type::rkf78, ode::ode_rkf78<double>>);
static_assert(std::same_as<adaptive_type::dopri54, ode::ode_dopri54<double>>);
static_assert(std::same_as<adaptive_type::vern65, ode::ode_vern65<double>>);
static_assert(std::same_as<adaptive_type::vern98, ode::ode_vern98<double>>);
static_assert(std::same_as<adaptive_type::gr15, ode::ode_gr15<double>>);

template <math::floating_point real> class SimulationTest : public ::testing::Test
{
  protected:
    std::shared_ptr<const nbody::system<real>> system;

    void SetUp() override
    {
        particle::particle_batch<real> bodies;
        bodies.add({"Probe", 0, 0, {1, 0, 0}, {0, 2, 0}});
        system = nbody::make_system(bodies);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(SimulationTest, Scalars);

TYPED_TEST(SimulationTest, BarnesHutUsesCurrentStageAndIndependentWorkspaces)
{
    using real = TypeParam;
    particle::particle_batch<real> bodies(units::normalized());
    for (int i = -4; i <= 4; ++i)
    {
        bodies.add({"mass", 1, 0, {static_cast<real>(i), 0, 0}, {}});
    }
    bodies.add({"tracer", 0, 0, {32, 0, 0}, {}});
    auto system = nbody::make_system(bodies, {.gravity = nbody::gravity_solver::barnes_hut});
    nbody::simulation first(system, ode::ode_euler<real>(0.125));
    first.step();
    EXPECT_EQ(first.state().vel.x.back(), -9.0 / 8192);

    nbody::simulation rk(system, ode::ode_rk4<real>(0.125));
    ode::ode_rk4<real> standalone(0.125);
    standalone.initialize(0, system->initial_state());
    standalone.solve_steps(*system, 3);
    rk.step();
    first.solve_steps(2);
    rk.solve_steps(2);
    EXPECT_EQ(rk.state().pos.x, standalone.get_sol().pos.x);
    EXPECT_EQ(rk.state().vel.x, standalone.get_sol().vel.x);
}

/* These rules do not depend on the number type, so each one is checked once. */
using SimulationRules = SimulationTest<double>;

TEST_F(SimulationRules, SharedSystemOutlivesCallerWithIndependentSolvers)
{
    nbody::simulation fixed(system, ode::ode_rk4<double>(0.25));
    nbody::simulation adaptive(system, ode::ode_gr15<double>(0.25), 3);
    system.reset();
    EXPECT_EQ(&fixed.system(), &adaptive.system());
    EXPECT_EQ(&fixed.state(), &fixed.solver().get_sol());
    fixed.step();
    fixed.step(0.125);
    fixed.solve_steps(2);
    EXPECT_EQ(fixed.time(), 0.875);
    EXPECT_NEAR(fixed.state().pos.y[0], 1.75, 1e-6);
    EXPECT_EQ(adaptive.time(), 3);
    EXPECT_EQ(adaptive.state().pos.y[0], 0);
    adaptive.solve(1);
    EXPECT_EQ(adaptive.time(), 4);
    EXPECT_EQ(adaptive.state().pos.y[0], 2);
    EXPECT_EQ(fixed.system().initial_state().pos.y[0], 0);
}

TEST_F(SimulationRules, FixedEndpointPolicyIsPreserved)
{
    nbody::simulation run(system, ode::ode_leapfrog<double>(1));
    run.solve(0.25);
    EXPECT_EQ(run.time(), 0);
    run.solve(0.25, ode::endpoint::exact);
    EXPECT_EQ(run.time(), 0.25);
    EXPECT_EQ(run.solver().get_dt(), 1);
}

/// Every duration-based recording must stop where a plain solve with the same policy stops.
TEST_F(SimulationRules, RecordingsShareTheEndpointPolicy)
{
    using enum ode::endpoint;
    const auto check = [&](std::optional<ode::endpoint> endpoint, double run_end, double expected) {
        const auto ends_at = [&](double expected, auto &&record) {
            nbody::simulation sim(system, ode::ode_leapfrog<double>(0.25));
            const nbody::trajectory<double> history = record(sim);
            EXPECT_EQ(sim.time(), expected);
            EXPECT_EQ(history.time(history.frame_count() - 1), expected);
        };
        const auto stream = [&](auto &sim, auto span) {
            nbody::recorder<double> capture;
            nbody::trajectory<double> history(system->particles().ids(), true);
            sim.record(span, capture, history, endpoint);
            return history;
        };
        const auto retain = [&](auto &sim, auto span) {
            nbody::recorder<double> capture;
            return sim.record(span, capture, endpoint);
        };
        const double span = 0.625;
        const time_input typed = 0.625;
        const auto ends = [&](auto &&record) { ends_at(expected, record); };
        ends_at(run_end, [&](auto &sim) { return sim.run(span, {.endpoint = endpoint}); });
        ends_at(run_end, [&](auto &sim) { return sim.run(typed, {.endpoint = endpoint}); });
        ends([&](auto &sim) { return retain(sim, span); });
        ends([&](auto &sim) { return retain(sim, typed); });
        ends([&](auto &sim) { return stream(sim, span); });
        ends([&](auto &sim) { return stream(sim, typed); });
    };
    /* Only the defaults differ: run() reaches the requested time, and record() keeps full steps. */
    check({}, 0.625, 0.5);
    check(fixed_step_nearest, 0.5, 0.5);
    check(fixed_step_before, 0.5, 0.5);
    check(fixed_step_after, 0.75, 0.75);
    check(exact, 0.625, 0.625);
}

/** run() makes a new trajectory. record() needs a recorder, and profile() is internal. */
template <class Simulation>
concept records_without_a_recorder = requires(Simulation &sim) { sim.record(1.0); } ||
                                     requires(Simulation &sim) { sim.record(1.0, {}); } ||
                                     requires(Simulation &sim) { sim.record_steps(1); };
template <class Simulation>
concept exposes_profile = requires(Simulation &sim) { sim.profile(1, {}, [] {}); };

TEST_F(SimulationRules, RunAndRecordHaveSeparateJobs)
{
    using simulation_type = nbody::simulation<double, ode::ode_leapfrog<double>>;
    static_assert(!records_without_a_recorder<simulation_type>);
    static_assert(!exposes_profile<simulation_type>);

    /* A duration below half a step used to return without moving. */
    simulation_type brief(system, ode::ode_leapfrog<double>(1));
    EXPECT_EQ(brief.run(0.25).frame_count(), 2u);
    EXPECT_EQ(brief.time(), 0.25);

    /* Both forms take the same three steps. */
    simulation_type owned(system, ode::ode_leapfrog<double>(0.25));
    auto supplied = owned;
    const auto history = owned.run_steps(3);
    nbody::recorder<double> capture;
    EXPECT_EQ(history.frame_count(), 4u);
    EXPECT_EQ(supplied.record_steps(3, capture).frame_count(), 4u);
    EXPECT_EQ(owned.time(), 0.75);
    EXPECT_EQ(owned.state().pos.x, supplied.state().pos.x);
}

TEST_F(SimulationRules, AdaptiveRecordingsRequireTheExactEndpoint)
{
    using enum ode::endpoint;
    nbody::simulation sim(system, ode::ode_dopri54<double>(0.25));
    nbody::recorder<double> capture;
    nbody::trajectory<double> history(system->particles().ids(), true);
    EXPECT_THROW((void)sim.run(1, {.endpoint = fixed_step_nearest}), std::invalid_argument);
    EXPECT_THROW((void)sim.record(1, capture, fixed_step_before), std::invalid_argument);
    EXPECT_THROW(sim.record(1, capture, history, fixed_step_after), std::invalid_argument);
    EXPECT_EQ(sim.time(), 0);
    EXPECT_EQ(history.frame_count(), 0u);
    sim.record(1, capture, history, exact);
    EXPECT_EQ(history.time(history.frame_count() - 1), 1);
}

TEST_F(SimulationRules, ResetRestoresInitialProposalAndTime)
{
    ode::ode_rkf45<double> solver(0.25);
    solver.set_dt_max(1);
    nbody::simulation run(system, solver, 2);
    run.step();
    EXPECT_GT(run.solver().get_dt(), 0.25);
    run.reset();
    EXPECT_EQ(run.solver().get_dt(), 0.25);
    EXPECT_EQ(run.solver().get_dt_max(), 1);
    EXPECT_EQ(run.time(), 2);
    EXPECT_EQ(run.state().pos.y[0], 0);
    EXPECT_EQ(run.solver().get_neval(), 0u);
    EXPECT_EQ(run.solver().get_nreject(), 0u);
    EXPECT_EQ(run.solver().get_nstep(), 0u);
}

TEST_F(SimulationRules, ThreadsBelongToTheSimulationAndChangeNoResult)
{
    particle::particle_batch<double> bodies(units::normalized());
    for (int i = 0; i < 40; ++i)
    {
        bodies.add({"mass", 1, 0, {std::cos(i), std::sin(i), 0.1 * i}, {}});
    }
    nbody::simulation one(nbody::make_system(bodies), ode::ode_rk4<double>(0.01));
    EXPECT_EQ(one.threads(), 1u);
    EXPECT_THROW(one.set_threads(0), std::invalid_argument);

    auto several = one;
    several.set_threads(3);
    auto copy = several;
    EXPECT_EQ(one.threads(), 1u);
    EXPECT_EQ(copy.threads(), 3u);
    one.solve_steps(5);
    several.solve_steps(5);
    copy.solve_steps(5);
    EXPECT_EQ(several.state().pos.x, one.state().pos.x);
    EXPECT_EQ(copy.state().pos.x, one.state().pos.x);
}

TEST_F(SimulationRules, RejectsMissingSystemAndInvalidTime)
{
    ode::ode_euler<double> solver(1);
    const auto invalid = std::numeric_limits<double>::infinity();
    EXPECT_THROW((void)nbody::simulation(system, solver, invalid), std::invalid_argument);
    system.reset();
    EXPECT_THROW((void)nbody::simulation(system, solver), std::invalid_argument);
}
} // namespace
