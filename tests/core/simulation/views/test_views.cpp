#include "astro.h"

#include <array>
#include <gtest/gtest.h>
#include <limits>

namespace
{
using namespace astro;

/** Const temporaries matter too, because they also bind to a const reference. */
template <typename T>
concept views_rvalue = requires(T t) { physical(std::move(t)); } || requires(T t) { try_physical(std::move(t)); } ||
                       requires(T t) { analyze(std::move(t)); };
template <typename T>
concept borrows_temporary = views_rvalue<T> || views_rvalue<const T> ||
                            std::constructible_from<typename T::physical_view, T> ||
                            std::constructible_from<analysis::analysis_view<T>, T>;
template <typename T>
concept viewable = requires(T &source, const T &fixed) {
    physical(source);
    physical(fixed);
    try_physical(fixed);
    analyze(fixed);
};
/** The free functions are the only spelling. */
template <typename T>
concept has_view_methods = requires(T &t) { t.physical(); } || requires(T &t) { t.try_physical(); } ||
                           requires(T &t) { t.analysis(); };

template <typename T>
concept length_range = requires(T &t) { kilometers(t); };

static_assert(viewable<trajectory> && !borrows_temporary<trajectory> && !has_view_methods<trajectory>);
static_assert(!viewable<particle_batch>);
static_assert(!length_range<std::vector<decltype(seconds(1))>>);

TEST(Views, OwnershipEpochAndLiveState)
{
    const auto scales = units::custom(kilometers(2), kilograms(3), seconds(4));
    particle_batch bodies(scales);
    const auto id = bodies.add({.name = "Body", .mass = kilograms(6), .radius = meters(500)}, kilometers(1, 2, 3),
                               meters_per_second(1, 0, 0));
    const simulation_options options{.initial_time = seconds(-8), .system = {.softening = meters(5)}};
    auto sim = make_sim<fixed::rk4>(bodies, seconds(2), options);
    static_assert(viewable<decltype(sim)> && !borrows_temporary<decltype(sim)> && !has_view_methods<decltype(sim)>);
    EXPECT_EQ(bodies.size(), 1u);
    EXPECT_NE(bodies.masses().data(), sim.system().particles().masses().data());
    EXPECT_EQ(sim.units(), scales);
    EXPECT_EQ(sim.time(), -2);
    EXPECT_EQ(sim.timestep(), 0.5);
    EXPECT_EQ(sim.mass(id), 2);
    EXPECT_EQ(sim.radius(id), 0.25);
    EXPECT_EQ(sim.position(id).x, 0.5);
    EXPECT_EQ(sim.velocity(id).x, 0.002);
    EXPECT_TRUE(sim.has_physical_units());
    ASSERT_TRUE(try_physical(sim));
    const auto state = physical(sim);
    EXPECT_EQ(state.softening(), meters(5));
    EXPECT_EQ(state.radius(id), meters(500));
    EXPECT_EQ(state.mass(id), kilograms(6));
    EXPECT_DOUBLE_EQ(state.mu(id).si(), constants::G.si() * 6);
    EXPECT_EQ(state.timestep(), seconds(2));
    EXPECT_EQ(state.time(), seconds(-8));
    sim.step();
    EXPECT_EQ(state.time(), seconds(-6));
    const auto [x, y, z] = meters(state.position(id));
    EXPECT_NEAR(x.value(), 1002., 1e-10);
    EXPECT_EQ(y.value(), 2000);
    EXPECT_EQ(z.value(), 3000);
    sim.reset();
    EXPECT_EQ(state.time(), seconds(-8));
    const auto storage = bodies.masses().data();
    auto moved = make_sim<fixed::rk4>(std::move(bodies), seconds(1));
    EXPECT_EQ(moved.system().particles().masses().data(), storage);
}

TEST(Views, SharedSystemEpochAndInvalidTimes)
{
    particle_batch bodies(units::si, {"A", 1});
    const auto source = make_system(bodies);
    auto sim = make_sim<fixed::rk4>(source, hours(1), std::chrono::hours{-2});
    EXPECT_EQ(sim.time(), -7200.);
    sim.step();
    EXPECT_EQ(sim.time(), -3600.);
    sim.reset();
    EXPECT_EQ(sim.time(), -7200.);
    particle_batch original(units::si, {"A", 1});
    const auto bad = std::numeric_limits<double>::infinity();
    EXPECT_THROW((void)make_sim<fixed::rk4>(std::move(original), seconds(1), {.initial_time = bad}),
                 std::invalid_argument);
    EXPECT_EQ(original.size(), 1u);
}

TEST(Views, RecordedSelectionDiagnosticsAndLazyPaths)
{
    particle_batch bodies(units::custom(kilometers(1), kilograms(1), seconds(2)));
    const auto a = bodies.add({"A", 1, 2, {1, 0, 0}, {0, 1, 0}});
    const auto b = bodies.add({"B", 0, 3, {5, 0, 0}, {0, 1, 0}});
    auto sim = make_sim<fixed::rk4>(bodies, seconds(1));
    const auto history =
        sim.run_steps(6, {.save = every_steps(3), .particles = {b, a}, .diagnostics = {.save_every = 2}});
    const auto data = physical(history);
    ASSERT_TRUE(try_physical(history));
    EXPECT_EQ(data.frame_count(), 3u);
    EXPECT_EQ(data.radius(a), kilometers(2));
    EXPECT_EQ(data.mass(b), kilograms(0));
    EXPECT_EQ(data.mu(a), physical(sim).mu(a));
    EXPECT_EQ(data.time(1), seconds(3));
    const auto frame = data.frame(0);
    EXPECT_EQ(frame.ids()[0], b);
    EXPECT_EQ(frame.time(), seconds(0));
    EXPECT_EQ(frame.positions()[0], data.position(0, b));
    EXPECT_EQ(frame.velocities()[1], data.velocity(0, a));
    EXPECT_EQ(frame.velocity(a), meters_per_second(0, 500, 0));
    EXPECT_EQ(frame.position(b), kilometers(5, 0, 0));
    const auto path = value(kilometers(physical(history).path(a)));
    static_assert(std::ranges::view<std::remove_cv_t<decltype(path)>>);
    EXPECT_EQ(path[0], (vec3{1., 0., 0.}));
    EXPECT_EQ(collect(si(data.velocities(a))).back(), (vec3{0., 500., 0.}));
    EXPECT_EQ(collect(value(seconds(data.times()))), (std::vector{0., 3., 6.}));
    const auto diagnostics = data.diagnostics();
    EXPECT_EQ(collect(diagnostics.accepted_steps()), (std::vector<std::size_t>{2, 4, 6}));
    EXPECT_EQ(collect(value(seconds(diagnostics.times()))), (std::vector{2., 4., 6.}));
    EXPECT_EQ(collect(si(diagnostics.timesteps())), (std::vector{1., 1., 1.}));
    EXPECT_EQ(diagnostics.evaluations().back(), sim.solver().get_neval());
    EXPECT_EQ(diagnostics.rejections().back(), 0u);
    EXPECT_THROW((void)data.frame(3), std::out_of_range);
    EXPECT_THROW((void)data.path({99}), std::out_of_range);
}

TEST(Views, ChunkBoundaryAndMissingVelocities)
{
    particle_batch bodies(units::si);
    const auto a = bodies.add({"A", 1, 0, {1, 2, 3}, {1, 0, 0}});
    auto sim = make_sim<fixed::euler>(bodies, 1.);
    const auto history = sim.run_steps(4097, {.save_velocities = false});
    const auto data = physical(history);
    for (std::size_t i : {4095, 4096, 4097})
    {
        const auto expected = meters(1. + i, 2., 3.);
        EXPECT_EQ(data.path(a)[i], expected);
        EXPECT_EQ(data.frame(i).position(a), expected);
        EXPECT_EQ(data.frame(i).positions().front(), expected);
    }
    EXPECT_THROW((void)data.velocity(0, a), std::logic_error);
    EXPECT_THROW((void)data.velocities(a), std::logic_error);
    EXPECT_THROW((void)data.frame(0).velocities(), std::logic_error);
}

TEST(Views, AnalysisAndUnitlessAccess)
{
    auto sim = make_sim<fixed::leapfrog>(presets::earth_system(), hours(1));
    const auto ids = sim.system().particles().ids();
    const auto results = analyze(sim);
    EXPECT_EQ(results.total_energy(), analysis::physical::total_energy(sim));
    EXPECT_EQ(results.distance(ids[0], ids[1]), analyze(sim).distance(ids[0], ids[1]));
    const auto history = sim.run_steps(3, {.save_velocities = true});
    const auto recorded = analyze(history);
    EXPECT_EQ(recorded.total_energy().values.back(), results.total_energy());
    EXPECT_EQ(recorded.distance(3, ids[0], ids[1]), results.distance(ids[0], ids[1]));
    EXPECT_EQ(recorded.conservation().size(), 4u);
    auto raw = make_sim<fixed::rk4>(presets::binary(), 0.1);
    EXPECT_FALSE(raw.has_physical_units());
    EXPECT_FALSE(try_physical(raw));
    EXPECT_THROW((void)physical(raw), std::invalid_argument);
    EXPECT_THROW((void)analyze(raw), std::invalid_argument);
    EXPECT_EQ(raw.mass({0}), 0.5);
    const auto numerical = raw.run_steps(1);
    EXPECT_FALSE(try_physical(numerical));
    EXPECT_THROW((void)physical(numerical), std::invalid_argument);
    EXPECT_THROW((void)make_sim<fixed::rk4>(presets::binary(), 1., {.initial_time = days(1)}),
                 std::invalid_argument);
}

TEST(Views, OwningRangesAndAngles)
{
    auto durations = minutes(std::vector{seconds(90), seconds(15)});
    EXPECT_EQ(collect(value(durations)), (std::vector{1.5, 0.25}));
    const std::array angles{degrees(0.), degrees(180.)};
    EXPECT_DOUBLE_EQ(collect(si(radians(angles))).back(), std::numbers::pi);
    const std::array rates{degrees_per_second(-1.)};
    EXPECT_EQ(collect(value(degrees_per_day(rates))).front(), -86400.);
    std::array lengths{meters(500.), meters(1500.)};
    const auto lazy = kilometers(lengths);
    lengths.front() = meters(250.);
    EXPECT_EQ(lazy.front(), kilometers(0.25));
}
} // namespace
