#include "core/analysis/system/measurements.h"
#include "core/ode/ode.h"

#include <functional>
#include <gtest/gtest.h>

namespace
{
using namespace astro;
template <math::floating_point real> class MeasurementTest : public ::testing::Test
{
  protected:
    auto simulation(bool coincident = false)
    {
        particle::particle_batch<real> bodies(units::normalized());
        const real x = coincident ? 0 : 2;
        bodies.add({"A", 1, 0, {}, {0, -1, 0}});
        bodies.add({"B", 3, 0, {x, 0, 0}, {0, 1, 0}});
        return nbody::simulation(nbody::make_system(bodies), ode::ode_rk4<real>(0.125));
    }

    static void check(real actual, real expected)
    {
        EXPECT_EQ(actual, expected);
    }
    static void check(vec3<real> actual, vec3<real> expected)
    {
        const auto &[ex, ey, ez] = expected;
        const auto &[x, y, z] = actual;
        EXPECT_EQ(x, ex);
        EXPECT_EQ(y, ey);
        EXPECT_EQ(z, ez);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(MeasurementTest, Scalars);

TYPED_TEST(MeasurementTest, IndividualQuantitiesMatchSnapshotsAndRecordedTimes)
{
    using real = TypeParam;
    auto sim = this->simulation();
    nbody::recorder<real> recorder({.save = nbody::at_times({0.0625, 0.25, 0.375}), .particles = {{1}, {0}}});
    const auto history = sim.record_steps(4, recorder);
    const auto live = analysis::measure(sim);
    const auto compare = [&](auto quantity, auto field) {
        this->check(quantity(sim), std::invoke(field, live));
        const auto series = quantity(history);
        const auto &[epochs, values] = series;
        ASSERT_EQ(epochs.size(), history.frame_count());
        ASSERT_EQ(values.size(), history.frame_count());
        for (std::size_t i = 0; i < history.frame_count(); ++i)
        {
            const auto expected = std::invoke(field, analysis::measure(history, i));
            EXPECT_EQ(epochs[i], history.frame(i).time);
            this->check(quantity(history, i), expected);
            this->check(values[i], expected);
        }
    };
    using Snapshot = analysis::measurements<real>;
    compare(analysis::kinetic_energy, &Snapshot::kinetic);
    compare(analysis::potential_energy, &Snapshot::potential);
    compare(analysis::total_energy, &Snapshot::energy);
    compare(analysis::linear_momentum, &Snapshot::momentum);
    compare(analysis::angular_momentum, &Snapshot::angular_momentum);
    compare(analysis::center_of_mass, &Snapshot::center);
    compare(analysis::center_of_mass_velocity, &Snapshot::center_velocity);
}

/* These rules do not depend on the number type, so each one is checked once. */
using MeasurementRules = MeasurementTest<double>;

TEST_F(MeasurementRules, PositionOnlyRecordingSupportsPotentialAndCenter)
{
    auto sim = simulation();
    nbody::recorder<double> recorder({.save_velocities = false});
    const auto history = sim.record_steps(1, recorder);
    EXPECT_EQ(analysis::potential_energy(history).values.front(), -1.5);
    EXPECT_EQ(analysis::center_of_mass(history, 0).x, 1.5);
    EXPECT_THROW((void)analysis::linear_momentum(history), std::invalid_argument);
    EXPECT_THROW((void)analysis::total_energy(history, 0), std::invalid_argument);
    EXPECT_THROW((void)analysis::kinetic_energy(history), std::invalid_argument);
    EXPECT_THROW((void)analysis::angular_momentum(history), std::invalid_argument);
    EXPECT_THROW((void)analysis::center_of_mass_velocity(history), std::invalid_argument);
    EXPECT_THROW((void)analysis::center_of_mass(history, 2), std::out_of_range);
}

TEST_F(MeasurementRules, KineticEnergyAndMomentumSkipSingularPotential)
{
    auto sim = simulation(true);
    nbody::recorder<double> recorder({.save_velocities = true});
    const auto history = sim.record_steps(0, recorder);
    EXPECT_THROW((void)analysis::potential_energy(history), std::domain_error);
    EXPECT_EQ(analysis::linear_momentum(history).values.at(0).y, 2);
    EXPECT_EQ(analysis::kinetic_energy(history, 0), 2);
    EXPECT_EQ(analysis::kinetic_energy(sim), 2);
}

TEST_F(MeasurementRules, EmptySeriesAndMissingMetadata)
{
    auto sim = simulation();
    nbody::trajectory<double> history(sim.system().particles().ids(), true);
    const auto empty = analysis::total_energy(history);
    const auto &[epochs, values] = empty;
    EXPECT_TRUE(epochs.empty());
    EXPECT_TRUE(values.empty());
    history.append(0, sim.state());
    EXPECT_THROW((void)analysis::total_energy(history), std::invalid_argument);
    nbody::recorder<double> subset({.particles = {{0}}});
    EXPECT_THROW((void)analysis::center_of_mass(sim.record_steps(0, subset)), std::invalid_argument);
}

TEST_F(MeasurementRules, SeriesOwnsResultsAcrossChunkBoundaries)
{
    particle::particle_batch<double> bodies;
    bodies.add({"A", 2, 0, {}, {1, 0, 0}});
    nbody::simulation sim(nbody::make_system(bodies), ode::ode_euler<double>(0.25));
    nbody::recorder<double> recorder;
    auto centers = analysis::center_of_mass(sim.record_steps(4097, recorder));
    static_assert(std::same_as<decltype(centers), analysis::time_series<double, vec3<double>>>);
    const auto &[epochs, values] = centers;
    ASSERT_EQ(values.size(), 4098u);
    EXPECT_EQ(epochs[4096], 1024);
    EXPECT_EQ(values[4097].x, 1024.25);
}
} // namespace
