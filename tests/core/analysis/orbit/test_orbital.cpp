#include "astro.h"

#include <gtest/gtest.h>

#include <cmath>
#include <limits>
#include <numbers>

namespace
{
using namespace astro;

template <typename T> class OrbitalTest : public ::testing::Test
{
};
using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(OrbitalTest, Scalars);

TEST(PhysicalAnalysis, EquivalentSystemsAndRecordedTimes)
{
    namespace physical = analysis::physical;
    const auto mu = meters_cubed_per_second_squared(4000.);
    const auto normalized = units::normalized(kilometers(1), mu);
    for (const auto &scales : {units::si, units::astronomical, normalized})
    {
        particle_batch bodies(scales);
        const auto a = bodies.set_primary({.name = "Primary", .mu = mu});
        const auto b = bodies.add({.name = "Tracer"}, kilometers(1, 0, 0), meters_per_second(0, 2, 0));
        auto sim = make_sim<fixed::leapfrog>(make_system(bodies), seconds(0.1));
        EXPECT_NEAR(kilometers(physical::distance(sim, a, b)).value(), 1, 1e-14);
        EXPECT_NEAR(physical::relative_velocity(sim, a, b).y.value(), 2, 1e-14);
        EXPECT_NEAR(physical::specific_orbital_energy(sim, a, b).value(), -2, 1e-13);
        EXPECT_NEAR(physical::specific_angular_momentum(sim, a, b).z.value(), 2000, 1e-10);
        EXPECT_NEAR(physical::semi_major_axis(sim, a, b)->value(), 1000, 1e-10);
        EXPECT_NEAR(physical::orbital_period(sim, a, b)->value(), 1000 * std::numbers::pi, 1e-10);
        EXPECT_EQ(physical::orbital_elements(sim, a, b).type, orbit_type::circular);
        EXPECT_NEAR(physical::eccentricity(sim, a, b).value(), 0, 1e-14);
        EXPECT_EQ(physical::inclination(sim, a, b).value(), 0);
        EXPECT_EQ(physical::measure(sim).energy(), physical::total_energy(sim));
        auto history = sim.run_steps(2, {.save_velocities = true});
        const auto series = physical::relative_position(history, a, b);
        const auto &[epochs, values] = series;
        ASSERT_EQ(values.size(), 3u);
        EXPECT_NEAR(epochs.back().value(), 0.2, 1e-14);
        EXPECT_EQ(values.back(), physical::relative_position(history, 2, a, b));
        EXPECT_EQ(values.back(), physical::relative_position(sim, a, b));
        EXPECT_EQ(physical::measure(history).values.back().center, physical::center_of_mass(sim));
        const auto drift = physical::conservation(history);
        EXPECT_EQ(drift.back().time, epochs.back());
        const auto &error = drift.front();
        EXPECT_EQ(error.energy_error, joules(0));
        EXPECT_FALSE(error.relative_energy_error);
    }
}

TEST(PhysicalAnalysis, StellarMomentumExceedsFloatRange)
{
    particle::particle_batch<float> bodies(units::astronomical);
    bodies.add({"A", 1, 0, {1, 0, 0}, {0, 1, 0}});
    bodies.add({"B", 1, 0, {-1, 0, 0}, {0, -1, 0}});
    nbody::simulation sim(nbody::make_system(bodies), ode::ode_rk4<float>(0.125f));
    const auto h = analysis::physical::angular_momentum(sim);
    EXPECT_GT(h.z.value(), std::numeric_limits<float>::max());
    EXPECT_EQ(analysis::physical::measure(sim).angular_momentum, h);
}

TEST(PhysicalAnalysis, RequiresPhysicalReferences)
{
    particle_batch bodies(units::normalized(), {"A", 1});
    auto sim = make_sim<fixed::leapfrog>(make_system(bodies), 0.1);
    const auto history = sim.run_steps(1);
    EXPECT_THROW((void)analysis::physical::total_energy(sim), std::invalid_argument);
    EXPECT_THROW((void)analysis::physical::total_energy(history), std::invalid_argument);
    EXPECT_EQ(analysis::total_energy(sim), 0);
}

TYPED_TEST(OrbitalTest, ReorderedSubsetMatchesLiveAndFrameMeasurements)
{
    using T = TypeParam;
    particle::particle_batch<T> bodies(units::normalized(2));
    bodies.add({"Other", 1, 0, {20, 0, 0}});
    const auto a = bodies.add({"A", 3, 0, {1, 2, 3}, {1, 1, 1}});
    const auto b = bodies.add({"B", 1, 0, {3, 2, 3}, {1, 3, 1}});
    nbody::simulation sim(nbody::make_system(bodies), ode::ode_rk4<T>(0.125));
    nbody::recorder<T> recorder({.save = nbody::at_times({0.0625, 0.25, 0.375}), .particles = {b, a}});
    const auto history = sim.record_steps(4, recorder);
    ASSERT_EQ(history.particle_count(), 2u);
    EXPECT_THROW((void)analysis::total_energy(history), std::invalid_argument);
    EXPECT_EQ(analysis::relative_position(history, 0, a, b).x, 2);
    EXPECT_EQ(analysis::relative_velocity(history, 0, b, a).y, -2);
    EXPECT_EQ(analysis::distance(history, 0, a, b), 2);
    EXPECT_EQ(analysis::relative_speed(history, 0, a, b), 2);
    EXPECT_EQ(analysis::specific_angular_momentum(history, 0, a, b).z, 4);
    EXPECT_EQ(analysis::specific_orbital_energy(history, 0, a, b), -2);
    EXPECT_EQ(analysis::radial_velocity(history, 0, a, b), 0);
    EXPECT_EQ(analysis::semi_major_axis(history, 0, a, b), 2);
    EXPECT_EQ(analysis::orbital_period(history, 0, a, b), 2 * std::numbers::pi_v<T>);

    const auto elements = analysis::orbital_elements(history, a, b);
    const auto compare = [&](auto quantity, auto field) {
        const auto series = quantity(history, a, b);
        const auto &[epochs, values] = series;
        ASSERT_EQ(values.size(), history.frame_count());
        for (std::size_t i = 0; i < history.frame_count(); ++i)
        {
            EXPECT_EQ(epochs[i], history.frame(i).time);
            EXPECT_EQ(values[i], quantity(history, i, a, b));
            EXPECT_EQ(values[i], elements.values[i].*field);
        }
        EXPECT_EQ(values.back(), quantity(sim, a, b));
    };
    using Elements = math::orbit::orbital_elements<T>;
    compare(analysis::eccentricity, &Elements::eccentricity);
    compare(analysis::semi_major_axis, &Elements::semi_major_axis);
    compare(analysis::orbital_period, &Elements::orbital_period);
    compare(analysis::inclination, &Elements::inclination);
    compare(analysis::longitude_of_ascending_node, &Elements::longitude_of_ascending_node);
    compare(analysis::argument_of_periapsis, &Elements::argument_of_periapsis);
    compare(analysis::true_anomaly, &Elements::true_anomaly);
}

TEST(Orbital, PositionOnlyAndMissingMetadata)
{
    auto bodies = presets::binary();
    const auto a = bodies.ids()[0];
    const auto b = bodies.ids()[1];
    auto sim = make_sim<fixed::leapfrog>(make_system(bodies), 0.01);
    const auto history = sim.run(0.02, {.particles = {b, a}, .save_velocities = false});
    EXPECT_EQ(analysis::distance(history, a, b).values.front(), 1);
    EXPECT_EQ(analysis::relative_position(history, a, b).values.front().x, 1);
    EXPECT_THROW((void)analysis::eccentricity(history, a, b), std::invalid_argument);
    EXPECT_THROW((void)analysis::relative_speed(history, 0, a, b), std::invalid_argument);
    EXPECT_THROW((void)analysis::distance(history, a, a), std::invalid_argument);
    EXPECT_THROW((void)analysis::distance(sim, b, b), std::invalid_argument);
    EXPECT_THROW((void)analysis::distance(history, a, {9}), std::out_of_range);
    EXPECT_THROW((void)analysis::distance(history, 99, a, b), std::out_of_range);

    trajectory raw(sim.system().particles().ids(), true);
    EXPECT_TRUE(analysis::distance(raw, a, b).values.empty());
    raw.append(0, sim.state());
    EXPECT_EQ(analysis::relative_speed(raw, 0, a, b), analysis::relative_speed(sim, a, b));
    EXPECT_THROW((void)analysis::orbital_period(raw, a, b), std::invalid_argument);

    /* A broken frame must not look like two bodies in one place and at relative rest. */
    const double nan = std::numeric_limits<double>::quiet_NaN();
    ode::state<double> broken;
    broken.resize(raw.particle_count());
    auto &[positions, velocities] = broken;
    positions.y[1] = nan;
    velocities.z[1] = nan;
    raw.append(1, broken);
    EXPECT_TRUE(std::isnan(analysis::distance(raw, 1, a, b)));
    EXPECT_TRUE(std::isnan(analysis::relative_speed(raw, 1, a, b)));
}

TEST(Orbital, RecordOnlyEarthAndMoonFromSolarSystem)
{
    particle_batch bodies(units::astronomical, presets::bodies::sun);
    const auto ids = bodies.add(presets::earth_system(), presets::orbits::earth);
    const auto earth = ids[0], moon = ids[1];
    auto sim = make_sim<adaptive::gr15>(make_system(bodies), hours(1));
    const auto initial = analysis::orbital_elements(sim, earth, moon);
    const auto history =
        sim.run(days(1), {.save = nbody::every(hours(6)), .particles = {earth, moon}, .save_velocities = true});
    ASSERT_EQ(history.particle_count(), 2u);
    const auto series = analysis::eccentricity(history, earth, moon);
    ASSERT_EQ(series.values.size(), 5u);
    EXPECT_EQ(series.values.front(), initial.eccentricity);
    EXPECT_NEAR(series.values.back(), analysis::eccentricity(sim, earth, moon), 1e-12);
    EXPECT_THROW((void)analysis::distance(history, {0}, moon), std::out_of_range);
}

TEST(Orbital, InclinedOrbitAndUnboundPeriods)
{
    particle_batch bodies(units::normalized());
    const auto a = bodies.set_primary({"Star", 2});
    const auto b = bodies.add({"Planet", 0}, {.semi_major_axis = 2,
                                              .eccentricity = 0.3,
                                              .inclination = 0.4,
                                              .longitude_of_ascending_node = 0.5,
                                              .argument_of_periapsis = 0.6,
                                              .true_anomaly = 5.0});
    const auto c = bodies.add({"Parabolic", 0, 0, {1, 0, 0}, {0, 2, 0}});
    const auto d = bodies.add({"Hyperbolic", 0, 0, {1, 0, 0}, {0, 3, 0}});
    auto sim = make_sim<fixed::leapfrog>(make_system(bodies), 0.01);
    EXPECT_NEAR(analysis::inclination(sim, a, b), 0.4, 1e-14);
    EXPECT_NEAR(analysis::longitude_of_ascending_node(sim, a, b), 0.5, 1e-14);
    EXPECT_NEAR(analysis::argument_of_periapsis(sim, a, b), 0.6, 1e-14);
    EXPECT_NEAR(analysis::true_anomaly(sim, a, b), 5.0, 1e-14);
    EXPECT_FALSE(analysis::orbital_period(sim, a, c));
    EXPECT_FALSE(analysis::orbital_period(sim, a, d));
    EXPECT_EQ(analysis::semi_major_axis(sim, a, c), std::numeric_limits<double>::infinity());
    EXPECT_LT(analysis::semi_major_axis(sim, a, d), 0);
}
} // namespace
