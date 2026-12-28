#include "astro.h"

#include <gtest/gtest.h>

namespace
{
using namespace astro;

TEST(Api, OrbitalHierarchy)
{
    particle_batch bodies(units::normalized(2));
    const body_properties moon{"Moon", 0};
    EXPECT_THROW(bodies.add(moon, {.semi_major_axis = 1}), std::invalid_argument);
    body star{"Star", 3, 0, {2, 3, 4}, {1, 2, 3}};
    const auto sun = bodies.set_primary(star);
    const auto planet = bodies.add({"Planet", 1}, {.semi_major_axis = 2});
    const auto satellite = bodies.add(planet, moon, {.semi_major_axis = 0.5});
    EXPECT_EQ(bodies.primary(), sun);
    EXPECT_EQ(bodies.size(), 3u);
    const auto &placed = get_particle(bodies, satellite);
    EXPECT_DOUBLE_EQ(placed.position.x, 4.5);
    EXPECT_DOUBLE_EQ(placed.velocity.y, 6);
    EXPECT_THROW(bodies.set_primary(satellite), std::invalid_argument);
    bodies.set_primary(planet);
    EXPECT_EQ(bodies.size(), 3u);
    bodies.shift_to_barycentric_frame();
    const auto &[pos, vel] = bodies.initial_state();
    EXPECT_DOUBLE_EQ(math::mech::center_of_mass(bodies.masses(), pos).x, 0);
    EXPECT_DOUBLE_EQ(math::mech::center_of_mass_velocity(bodies.masses(), vel).y, 0);
    EXPECT_DOUBLE_EQ(pos.x[1] - pos.x[0], 2);
    bodies.erase(planet);
    EXPECT_FALSE(bodies.primary());
}

TEST(Api, BarycentricShiftIsOptionalAndPreservesRelativeMotion)
{
    particle_batch bodies(units::normalized(2));
    bodies.add({"A", 3, 0, {2, 0, 0}, {0, 4, 0}});
    bodies.add({"B", 1, 0, {6, 0, 0}, {0, 8, 0}});
    auto original = bodies;
    const auto unchanged = make_system(original);
    const auto &[original_pos, original_vel] = unchanged->initial_state();
    EXPECT_EQ(original_pos.x[0], 2);
    EXPECT_EQ(original_vel.y[0], 4);

    const auto shifted = make_system(bodies, {.softening = 0.125,
                                              .gravity = gravity_solver::barnes_hut,
                                              .opening_angle = 0.25,
                                              .shift_to_barycentric_frame = true});
    const auto &[pos, vel] = shifted->initial_state();
    EXPECT_EQ(pos.x[0], -1);
    EXPECT_EQ(pos.x[1], 3);
    EXPECT_EQ(vel.y[0], -1);
    EXPECT_EQ(vel.y[1], 3);
    const auto &config = shifted->config();
    const auto &[G, softening, gravity, opening_angle] = config;
    EXPECT_EQ(G, 2);
    EXPECT_EQ(softening, 0.125);
    EXPECT_EQ(gravity, gravity_solver::barnes_hut);
    EXPECT_EQ(opening_angle, 0.25);
}

TEST(Api, UndefinedBarycenterPreservesBatch)
{
    particle_batch bodies;
    bodies.add({"Tracer", 0, 0, {1, 2, 3}, {4, 5, 6}});
    EXPECT_THROW((void)make_system(bodies, {.shift_to_barycentric_frame = true}), std::domain_error);
    ASSERT_EQ(bodies.size(), 1u);
    const auto &[pos, vel] = bodies.initial_state();
    EXPECT_EQ(pos.x[0], 1);
    EXPECT_EQ(vel.z[0], 6);
    EXPECT_NO_THROW((void)make_system(bodies));
}

TEST(Api, DurationAndRecording)
{
    particle_batch bodies(units::astronomical, {.name = "Sun", .mass = 1});
    bodies.add({.name = "Earth", .mass = earth_masses(1)}, {.semi_major_axis = au(1)});
    auto source = make_system(bodies);
    auto sim = make_sim<fixed::leapfrog>(source, hours(12));
    auto history = sim.run(days(3), {.save = every(days(1)), .save_velocities = true});
    ASSERT_EQ(history.frame_count(), 4u);
    EXPECT_DOUBLE_EQ(history.frame(1).time, 1.0 / 365.25);
    EXPECT_DOUBLE_EQ(*history.metadata()->settings->save_interval, 1.0 / 365.25);
    sim.reset();
    auto times = sim.run(days(3), {.save = at_times({hours(1), days(2)}), .initial = false, .final = false});
    ASSERT_EQ(times.frame_count(), 2u);
    EXPECT_DOUBLE_EQ(times.frame(0).time, 1.0 / (365.25 * 24));
    sim.reset();
    sim.step(hours(6));
    sim.solve(hours(6), ode::endpoint::exact);
    EXPECT_DOUBLE_EQ(sim.time(), 0.5 / 365.25);
    EXPECT_EQ(sim.run_steps(4, {.save = every_steps(2)}).frame_count(), 3u);
    EXPECT_EQ(sim.run_steps(2).frame_count(), 3u);
    EXPECT_THROW((void)sim.run(days(2), {.save = at_times({days(2), days(1)})}), std::invalid_argument);
}

TEST(Api, ChronoAndPhysicalTimesShareOneScale)
{
    particle_batch bodies(units::si, {"Star", 1});
    auto sim = make_sim<fixed::leapfrog>(make_system(bodies), std::chrono::milliseconds{125});
    sim.step(seconds(0.25));
    sim.solve(std::chrono::milliseconds{250});
    EXPECT_EQ(sim.time(), 0.5);
    auto history = sim.run(seconds(1), {.save = every(std::chrono::milliseconds{250})});
    EXPECT_EQ(history.frame_count(), 5u);
}

TEST(Api, CustomUnitsAndSolverFamilies)
{
    constexpr unit_system scales{units::kilometer, units::earth_mass, units::day};
    static_assert(scales.convert(hours(12)) == 0.5);
    static_assert(scales == unit_system{units::kilometer, units::earth_mass, units::day});
    particle_batch bodies(scales);
    bodies.set_primary({"Earth", earth_masses(1), kilometers(6371)});
    math::orbit::orbital_elements<double> orbit{.semi_major_axis = 7000};
    bodies.add({"Probe", 0}, orbit);
    EXPECT_DOUBLE_EQ(bodies.radii()[0], 6371);
    EXPECT_DOUBLE_EQ(bodies.initial_state().pos.x[1], 7000);
    const auto source = make_system(bodies);
    auto first = make_sim<adaptive::dopri54>(source, seconds(1));
    auto second = make_sim<adaptive::gr15>(source, seconds(1));
    first.solve(minutes(1));
    second.solve(minutes(1));
    EXPECT_NEAR(first.time(), second.time(), 1e-14);
}

/** One recorder can move to a system with other scales, because times keep their units. */
TEST(Api, SaveTimesWithUnitsFollowTheSystem)
{
    const auto star = [](const unit_system &scales) {
        particle_batch bodies(scales, {"Star", solar_masses(1)});
        return make_sim<fixed::leapfrog>(make_system(bodies), hours(12));
    };
    recorder capture({.save = at_times({hours(12), days(1.5)}), .initial = false, .final = false});
    EXPECT_TRUE(capture.save_times().empty());

    auto metric = star(units::si);
    EXPECT_EQ(metric.record(days(2), capture).frame_count(), 2u);
    EXPECT_EQ(capture.save_times(), (std::vector<double>{43'200, 129'600}));

    auto planets = star(units::astronomical);
    EXPECT_EQ(planets.record(days(2), capture).frame_count(), 2u);
    EXPECT_DOUBLE_EQ(capture.save_times().back(), 1.5 / 365.25);
}

TEST(Api, NormalizedUsesNumericTimesOnly)
{
    particle_batch bodies(units::normalized(2.5));
    bodies.set_primary({.name = "Star", .mass = 1});
    EXPECT_THROW(bodies.add({"Test", 0}, {.semi_major_axis = au(1)}), std::invalid_argument);
    auto source = make_system(bodies);
    EXPECT_EQ(source->config().G, 2.5);
    EXPECT_THROW(make_sim<adaptive::gr15>(source, days(1)), std::invalid_argument);
    auto sim = make_sim<fixed::rk4>(source, 0.01);
    EXPECT_THROW((void)sim.run(1, {.save = every(days(1))}), std::invalid_argument);
    EXPECT_EQ(sim.run(0.02).frame_count(), 3u);
}
} // namespace

/** Every method needs a first step, and only adaptive ones accept error controls. */
template <class Method>
concept starts_without_a_step = requires { Method({.rtol = 1e-10}); };
template <class Method>
concept accepts_tolerances = requires { Method({.dt = 1, .rtol = 1e-10}); };
static_assert(accepts_tolerances<astro::adaptive::dopri54> && !starts_without_a_step<astro::adaptive::dopri54>);
static_assert(!accepts_tolerances<astro::fixed::leapfrog>);

TEST(Api, ConfiguredMethodsResolvePhysicalStepsAndEpoch)
{
    using namespace astro;
    const auto scales = units::normalized(solar_masses(1), years(100'000));
    particle_batch bodies(scales);
    bodies.add({"A", 1, 0, {-.5, 0, 0}, {0, -.5, 0}});
    bodies.add({"B", 1, 0, {.5, 0, 0}, {0, .5, 0}});
    const initial_conditions initial{std::move(bodies), years(100)};

    for (const auto &method : {fixed::leapfrog(years(100)), fixed::leapfrog({.dt = years(100)})})
    {
        auto lf = make_sim(initial, method);
        EXPECT_DOUBLE_EQ(lf.time(), .001);
        EXPECT_DOUBLE_EQ(lf.timestep(), .001);
        EXPECT_TRUE(lf.run(years(500)).has_velocities());
    }

    const adaptive::dopri54 separate_step(
        years(100), {.rtol = 1e-10, .atol = 1e-12, .min_dt = years(1), .max_dt = years(500), .max_retries = 12});
    const adaptive::dopri54 all_named(
        {.dt = years(100), .rtol = 1e-10, .atol = 1e-12, .min_dt = years(1), .max_dt = years(500), .max_retries = 12});
    for (const auto &method : {separate_step, all_named})
    {
        auto dp = make_sim(initial, method);
        EXPECT_DOUBLE_EQ(dp.timestep(), .001);
        EXPECT_DOUBLE_EQ(dp.solver().get_rtol(), 1e-10);
        EXPECT_DOUBLE_EQ(dp.solver().get_atol(), 1e-12);
        EXPECT_DOUBLE_EQ(dp.solver().get_dt_min(), .00001);
        EXPECT_DOUBLE_EQ(dp.solver().get_dt_max(), .005);
        EXPECT_EQ(dp.solver().get_max_retries(), 12u);
        EXPECT_FALSE(dp.run(years(500), {.save_velocities = false}).has_velocities());
    }
}
