/* Verify physical system ownership, derivative evaluation and integration. */
#include "core/ode/ode.h"
#include "core/system/system.h"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace
{
using namespace astro;
static_assert(ode::ode_function<const nbody::system<float>, float>);
static_assert(ode::ode_function<const nbody::system<double>, double>);

static_assert(ode::nbody_system<nbody::system<float>, float>);
static_assert(ode::nbody_system<const nbody::system<double>, double>);
static_assert(!ode::nbody_system<nbody::system<float>, double>);

using Callback = void(double, const ode::state<double> &, ode::derivative<double> &);
static_assert(ode::ode_function<Callback, double>);
static_assert(!ode::nbody_system<Callback, double>);

template <typename real> class SystemTest : public ::testing::Test
{
  protected:
    particle::particle_batch<real> bodies{units::normalized()};
    nbody::system_options<real> config{};

    /* Equal masses, unit separation, angular frequency one. */
    void SetUp() override
    {
        bodies.add({"A", 0.5, 0, {-0.5, 0, 0}, {0, -0.5, 0}});
        bodies.add({"B", 0.5, 0, {0.5, 0, 0}, {0, 0.5, 0}});
    }

    void expect_owned_particles(const nbody::system<real> &system)
    {
        bodies.erase({0});
        EXPECT_EQ(system.particles().size(), 2u);
        EXPECT_EQ(system.config().softening, 4);
    }

    ode::state<real> stage_state(const nbody::system<real> &system)
    {
        auto stage = system.initial_state();
        stage.pos.x[1] = 2.5;
        stage.vel.set(0, {1, 2, 3});
        return stage;
    }

    void expect_derivative(const nbody::system<real> &system, const ode::state<real> &stage,
                           const ode::derivative<real> &out)
    {
        const auto &[drdt, dvdt] = out;
        EXPECT_EQ(drdt.x, stage.vel.x);
        EXPECT_EQ(drdt.y, stage.vel.y);
        EXPECT_EQ(drdt.z, stage.vel.z);
        EXPECT_EQ(dvdt.x[0], static_cast<real>(3.0 / 125));
        EXPECT_EQ(dvdt.x[1], -dvdt.x[0]);
        EXPECT_EQ(system.initial_state().pos.x[1], 0.5);
    }

    void reject_sizes(const nbody::system<real> &system, ode::state<real> &state, ode::derivative<real> &out)
    {
        out.resize(1);
        out.drdt.x[0] = 17;
        EXPECT_THROW(system(0, state, out), std::invalid_argument);
        state.resize(1);
        EXPECT_THROW(system(0, state, out), std::invalid_argument);
    }

    void reject_fields(const nbody::system<real> &system, ode::state<real> &state, ode::derivative<real> &out)
    {
        state.resize(2);
        out.resize(2);
        state.vel.y.clear();
        EXPECT_THROW(system(0, state, out), std::invalid_argument);
        out.dvdt.z.clear();
        EXPECT_THROW(system(0, system.initial_state(), out), std::invalid_argument);
    }

    nbody::system<real> tracer_system()
    {
        particle::particle_batch<real> batch;
        batch.add({"Probe", 0, 0, {1, 0, 0}, {0, 2, 0}});
        return nbody::system<real>(std::move(batch));
    }

    static void advance(const nbody::system<real> &system, auto &solver)
    {
        solver.initialize(0, system.initial_state());
        solver.solve_steps(system, 16);
        EXPECT_EQ(solver.get_t(), 0.125);
        const auto &[pos, vel] = solver.get_sol();
        EXPECT_NEAR(pos.x[1], 0.5 * std::cos(0.125), 0.001);
        EXPECT_NEAR(vel.x[1], -0.5 * std::sin(0.125), 0.001);
    }

    static void check_other_integrators(const nbody::system<real> &system, real dt)
    {
        ode::ode_euler_cromer<real> cromer(dt);
        ode::ode_leapfrog<real> leapfrog(dt);
        ode::ode_adams_bashforth<real> ab4(dt);
        ode::ode_whfast<real> whfast(dt);
        advance(system, cromer);
        advance(system, leapfrog);
        advance(system, ab4);
        advance(system, whfast);
    }

    static void check_independence(const nbody::system<real> &system, ode::ode_euler<real> &euler,
                                   const ode::ode_rk4<real> &rk4)
    {
        const auto x = rk4.get_sol().pos.x[1];
        euler.step(system);
        EXPECT_EQ(rk4.get_sol().pos.x[1], x);
        EXPECT_EQ(rk4.get_nstep(), 16u);
        EXPECT_EQ(system.initial_state().pos.x[1], 0.5);
    }

    void check_adaptive_orbit(auto &solver, std::size_t stages)
    {
        const nbody::system<real> system(bodies, config);
        const real period = 2 * std::numbers::pi_v<real>;
        const real tolerance = std::max(real{1e-11}, 8 * std::numeric_limits<real>::epsilon());
        solver.set_tolerances(tolerance, tolerance);
        solver.initialize(0, system.initial_state());
        solver.solve(system, period);
        EXPECT_NEAR(solver.get_t(), period, 100 * period * std::numeric_limits<real>::epsilon());
        EXPECT_GT(solver.get_nreject(), 0u);
        EXPECT_EQ(solver.get_neval(), stages * (solver.get_nstep() + solver.get_nreject()));
        expect_return(system, solver.get_sol(), 200 * tolerance);
        expect_conservation(solver.get_sol(), 200 * tolerance);
    }

    void expect_return(const nbody::system<real> &system, const ode::state<real> &state, double tolerance)
    {
        const auto &[pos, vel] = state;
        for (std::size_t i = 0; i < 2; ++i)
        {
            EXPECT_NEAR(pos.x[i], system.initial_state().pos.x[i], tolerance);
            EXPECT_NEAR(pos.y[i], 0, tolerance);
            EXPECT_NEAR(vel.x[i], 0, tolerance);
            EXPECT_NEAR(vel.y[i], system.initial_state().vel.y[i], tolerance);
        }
    }

    void expect_conservation(const ode::state<real> &state, double tolerance)
    {
        const auto &[pos, vel] = state;
        const auto separation = math::vec::distance(pos.at(0), pos.at(1));
        const auto energy = 0.25 * (math::vec::squared_magnitude(vel.at(0)) + math::vec::squared_magnitude(vel.at(1))) -
                            0.25 / separation;
        const auto angular_momentum =
            0.5 * (math::vec::cross(pos.at(0), vel.at(0)).z + math::vec::cross(pos.at(1), vel.at(1)).z);
        EXPECT_NEAR(energy, -0.125, tolerance);
        EXPECT_NEAR(angular_momentum, 0.25, tolerance);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(SystemTest, Scalars);

TYPED_TEST(SystemTest, SixIntegratorsShareOnePhysicalSystem)
{
    const auto system = nbody::make_system(this->bodies, this->config);
    constexpr TypeParam dt = TypeParam{1} / 128;
    ode::ode_euler<TypeParam> euler(dt);
    ode::ode_rk4<TypeParam> rk4(dt);
    this->advance(*system, euler);
    this->advance(*system, rk4);
    this->check_other_integrators(*system, dt);
    this->check_independence(*system, euler, rk4);
}

TYPED_TEST(SystemTest, RK4CircularBinaryReturnsAfterOneOrbit)
{
    const nbody::system<TypeParam> system(this->bodies, this->config);
    constexpr int steps = 1024;
    ode::ode_rk4<TypeParam> solver(2 * std::numbers::pi_v<TypeParam> / steps);
    solver.initialize(0, system.initial_state());
    solver.solve_steps(system, steps);
    const double tolerance = 1e-9 + 512 * std::numeric_limits<TypeParam>::epsilon();
    this->expect_return(system, solver.get_sol(), tolerance);
    this->expect_conservation(solver.get_sol(), tolerance);
}

/// Each solver rejects its first step of this size, so the count of evaluations covers retries too.
TYPED_TEST(SystemTest, EmbeddedSolversReturnACircularBinaryAfterOneOrbit)
{
    const auto check = [&](auto solver, std::size_t stages) {
        SCOPED_TRACE(solver.get_name());
        this->check_adaptive_orbit(solver, stages);
    };
    using embedded = ode::embedded<TypeParam>;
    check(typename embedded::rkf45(1), 6);
    check(typename embedded::dopri54(1), 7);
    check(typename embedded::rkf78(2), 13);
    check(typename embedded::vern65(2), 9);
    check(typename embedded::vern98(4), 16);
}

TYPED_TEST(SystemTest, GR15CircularBinaryReturnsAfterOneOrbit)
{
    using real = TypeParam;
    const nbody::system<real> system(this->bodies, this->config);
    const real period = 2 * std::numbers::pi_v<real>;
    ode::ode_gr15<real> solver(4);
    /* Require the first PRS23 proposal to be less than a quarter orbit step. */
    solver.set_tolerances(0, real{1e-9});
    solver.initialize(0, system.initial_state());
    solver.solve(system, period);
    EXPECT_GT(solver.get_nreject(), 0u);
    EXPECT_NEAR(solver.get_t(), period, 10 * std::numeric_limits<real>::epsilon());
    const auto tolerance = 200 * std::numeric_limits<real>::epsilon();
    this->expect_return(system, solver.get_sol(), tolerance);
    this->expect_conservation(solver.get_sol(), tolerance);
}

/* These rules do not depend on the number type, so each one is checked once. */
using SystemRules = SystemTest<double>;

/// Every field takes part in the comparison, so no changed gravity setting goes unnoticed.
TEST_F(SystemRules, ConfigurationsCompareEveryField)
{
    const nbody::system_config<double> reference{.G = 2, .softening = 0.25, .opening_angle = 0.75};
    EXPECT_EQ(reference, (nbody::system_config<double>{.G = 2, .softening = 0.25, .opening_angle = 0.75}));
    const auto differs = [&](auto change) {
        auto other = reference;
        change(other);
        return other != reference;
    };
    EXPECT_TRUE(differs([](auto &config) { config.G = 3; }));
    EXPECT_TRUE(differs([](auto &config) { config.softening = 0; }));
    EXPECT_TRUE(differs([](auto &config) { config.gravity = nbody::gravity_solver::barnes_hut; }));
    EXPECT_TRUE(differs([](auto &config) { config.opening_angle = 0.5; }));
}

TEST_F(SystemRules, FactoryPreservesStorageOnFailureAndTransfersItOnRetry)
{
    const auto *masses = bodies.masses().data();
    const auto *positions = bodies.initial_state().pos.x.data();
    config.opening_angle = -1;
    EXPECT_THROW((void)nbody::make_system(bodies, config), std::invalid_argument);
    config = {.softening = -1};
    EXPECT_THROW((void)nbody::make_system(bodies, config), std::invalid_argument);
    ASSERT_EQ(bodies.size(), 2u);
    EXPECT_EQ(bodies.masses().data(), masses);
    EXPECT_EQ(bodies.initial_state().pos.x.data(), positions);

    config.softening = 0;
    auto system = nbody::make_system(bodies, config);
    static_assert(std::same_as<decltype(system), std::shared_ptr<const nbody::system<double>>>);
    EXPECT_EQ(system->particles().masses().data(), masses);
    EXPECT_EQ(system->initial_state().pos.x.data(), positions);
    EXPECT_EQ(system->config().G, 1);
}

TEST_F(SystemRules, UsesStageCoordinatesAndConfiguredSoftening)
{
    bodies = particle::particle_batch<double>(units::normalized(2));
    SetUp();
    config.softening = 4;
    const nbody::system<double> system(bodies, config);
    expect_owned_particles(system);
    const auto stage = stage_state(system);
    ode::derivative<double> out;
    out.resize(2);
    system(1, stage, out);
    expect_derivative(system, stage, out);
}

TEST_F(SystemRules, RejectsMismatchedBuffersBeforeWriting)
{
    const nbody::system<double> system(bodies);
    auto state = system.initial_state();
    ode::derivative<double> out;
    reject_sizes(system, state, out);
    reject_fields(system, state, out);
    EXPECT_EQ(out.drdt.x[0], 17);
}

TEST_F(SystemRules, SingleTracerDriftsFreely)
{
    const auto system = tracer_system();
    ode::ode_leapfrog<double> solver(0.25);
    solver.initialize(0, system.initial_state());
    solver.solve(system, 1);
    EXPECT_EQ(solver.get_sol().pos.x[0], 1);
    EXPECT_EQ(solver.get_sol().pos.y[0], 2);
    EXPECT_EQ(solver.get_sol().vel.y[0], 2);
}

TEST_F(SystemRules, EmptyBatchesAreRejectedAndSettingsHaveDefaults)
{
    particle::particle_batch<double> batch;
    EXPECT_THROW((void)nbody::system<double>(batch), std::invalid_argument);
    EXPECT_THROW((void)nbody::make_system(batch), std::invalid_argument);
    batch.add({"A", 1});
    const auto system = nbody::make_system(batch);
    EXPECT_EQ(system->config().G, nbody::system_config<double>{}.G);
    EXPECT_EQ(system->config().softening, 0);
}
} // namespace
