/** @file
 * Verify trajectory adapters, coordinate frames, scientific quantities and persistence.
 */
#include "astro.h"
#include "plot.h"
#include "io.h"
#include <gtest/gtest.h>
#include <sstream>

#ifdef ASTRO_TEST_HDF5
#include "io/hdf5/hdf5_reader.h"
#include "io/hdf5/hdf5_writer.h"
#include <random>
#endif

namespace
{
constexpr std::array ids{astro::particle_id{9}, astro::particle_id{2}};

/// Append known XYZ samples at irregular epochs for projection checks.
void record_positions(auto &target)
{
    astro::ode::state<float> state;
    state.resize(2);
    auto &[position, velocity] = state;
    for (float t : {-1.f, 0.f, 4.f})
    {
        position.set(0, {t, 10 + t, 20 + t});
        position.set(1, {-t, 30 + t, 40 + t});
        target.append(t, state);
    }
}

/// Verify body order and projected coordinates against the fixture.
void check(const plots::figure &fig, double first, double second, bool spatial = false)
{
    ASSERT_EQ(fig.lines().size(), 2u);
    EXPECT_TRUE(fig.equal_scale());
    EXPECT_EQ(fig.spatial(), spatial);
    const auto &[name, x, y, z] = *fig.lines().front();
    EXPECT_EQ(name, "Body 9");
    EXPECT_EQ(x.front(), first);
    EXPECT_EQ(y.front(), second);
    ASSERT_EQ(y.size(), 3u);
    EXPECT_EQ(y.values().back(), second + 5);
    if (spatial)
    {
        EXPECT_EQ(z.front(), 19);
    }
    else
    {
        EXPECT_TRUE(z.empty());
    }
    const auto &[other, a, b, c] = *fig.lines().back();
    EXPECT_EQ(other, "Body 2");
    if (spatial)
    {
        EXPECT_EQ(c.values().back(), 44);
    }
}

TEST(TrajectoryPlots, ProjectionOrderAndOwnedSamples)
{
    namespace path = plots::trajectory;
    astro::nbody::trajectory<float> history(ids);
    EXPECT_THROW((void)path::xy(history), std::invalid_argument);
    record_positions(history);
    auto layout =
        plots::matrix({path::xy(history), path::xz(history), path::yz(history), path::xyz(history, {.azimuth = 15})});
    history = astro::nbody::trajectory<float>(ids);
    EXPECT_TRUE(layout.at(0, 0).times().empty());
    layout.animate();
    EXPECT_EQ(layout.at(0, 0).times().data(), layout.at(1, 1).times().data());
    EXPECT_EQ(layout.at(1, 1).times().back(), 4);
    check(layout.at(0, 0), -1, 9);
    check(layout.at(0, 1), -1, 19);
    check(layout.at(1, 0), 9, 19);
    check(layout.at(1, 1), -1, 9, true);
    const auto [elevation, azimuth] = layout.at(1, 1).initial_view();
    EXPECT_EQ(azimuth, 15);
}

TEST(TrajectoryPlots, RecordedNames)
{
    auto sim = astro::make_sim<astro::fixed::leapfrog>(astro::presets::binary(), .01);
    const auto fig = plots::trajectory::xy(sim.run(.1));
    ASSERT_EQ(fig.lines().size(), 2u);
    const auto &[name, x, y, z] = *fig.lines().front();
    EXPECT_EQ(name, "A");
    EXPECT_FALSE(x.empty());
}

#ifdef ASTRO_TEST_HDF5
class FileProjection : public testing::Test
{
  protected:
    std::filesystem::path file =
        std::filesystem::temp_directory_path() / ("astro-projection-" + std::to_string(std::random_device{}()) + ".h5");
    /// Release resources owned by this test fixture.
    void TearDown() override
    {
        std::filesystem::remove(file);
    }
};

TEST_F(FileProjection, ReaderAndMemoryUseSameProjections)
{
    io::hdf5_writer<float> writer(file);
    writer.initialize(ids, false);
    record_positions(writer);
    writer.close();
    auto fig = plots::trajectory::xyz(io::hdf5_reader<float>(file));
    fig.animate();
    ASSERT_EQ(fig.times().size(), 3u);
    EXPECT_EQ(fig.times().front(), -1);
    check(fig, -1, 9, true);
    const io::hdf5_reader<float> reader(file);
    check(plots::trajectory::xy(reader), -1, 9);
    check(plots::trajectory::xz(reader), -1, 19);
    check(plots::trajectory::yz(reader), 9, 19);
}
#endif
} // namespace

TEST(Stage19, LinkedMeasurements)
{
    auto sim = astro::make_sim<astro::fixed::leapfrog>(astro::presets::binary(), .01, {.initial_time = -1});
    std::ostringstream out;
    const astro::run_options options{.save = astro::every_steps(2), .diagnostics = {.save_every = 1}};
    const auto history = sim.report(io::console{.output = &out}).run(.1, options);
    EXPECT_TRUE(out.str().contains("Accepted steps"));
    plots::measurements data(history);
    const auto time = data.time();
    EXPECT_EQ(time.front(), -1);
    EXPECT_EQ(data.energy_error().front(), 0);
    EXPECT_EQ(data.total_energy().front(), -.125);
    EXPECT_EQ(data.kinetic_energy().front(), .125);
    EXPECT_EQ(data.potential_energy().front(), -.25);
    EXPECT_EQ(data.momentum_error().front(), 0);
    EXPECT_EQ(data.angular_momentum_error().front(), 0);
    EXPECT_EQ(data.center_of_mass_drift().front(), 0);
    const auto matrix = plots::matrix({{plots::figure::xy().line(time, data.total_energy())},
                                       {plots::figure::xy().line(time, data.linear_momentum())},
                                       {plots::figure::xy().line(time, data.angular_momentum())}})
                            .sharex();
    const auto &[clock, steps, evaluations, rejections] = plots::diagnostics(history);
    EXPECT_GT(clock.size(), time.size());
    const auto &[t, a, e, i, node, peri, f, period] = plots::orbit(history, history.ids()[0], history.ids()[1]);
    EXPECT_TRUE(std::isnan(peri.front()));
    EXPECT_TRUE(std::isnan(node.front()));
    EXPECT_NEAR(a.front(), 1, 1e-12);
    EXPECT_NEAR(period.front(), 2 * std::numbers::pi, 1e-12);
    auto positions = sim.run(.1, {.save_velocities = false});
    EXPECT_THROW((void)plots::measurements(positions).total_energy(), std::invalid_argument);
}

/** Bodies released from rest fall straight together, so no frame has orbital elements. */
TEST(Stage19, RadialMotionLeavesOrbitGaps)
{
    astro::particle_batch bodies;
    const auto first = bodies.add({.mass = 1, .position = {-1, 0, 0}});
    const auto second = bodies.add({.mass = 1, .position = {1, 0, 0}});
    auto sim = astro::make_sim<astro::fixed::leapfrog>(std::move(bodies), .01);
    const auto history = sim.run(.05);
    const auto orbit = plots::orbit(history, first, second);
    ASSERT_EQ(orbit.time.size(), history.frame_count());
    for (const auto &element : {orbit.semi_major_axis, orbit.eccentricity, orbit.inclination, orbit.period})
    {
        EXPECT_TRUE(std::ranges::all_of(element.values(), [](double x) { return std::isnan(x); }));
    }
}

#ifdef ASTRO_TEST_HDF5
#include "io/hdf5.h"
TEST_F(FileProjection, PhysicalReader)
{
    using namespace astro;
    auto binary = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)},
                                  units::astronomical);
    auto sim = make_sim<fixed::leapfrog>(std::move(binary), hours(1));
    io::hdf5(file).write(sim.run(hours(2)));
    const io::hdf5_reader<> reader(file);
    const auto fig = plots::trajectory::xy<units::kilometer>(reader);
    const auto &[name, x, y, z] = *fig.lines()[1];
    EXPECT_NEAR(x.front(), 149597870.7, 1e-5);
    EXPECT_EQ(x.unit(), "km");
}

TEST_F(FileProjection, FileConvenience)
{
    auto sim = astro::make_sim<astro::fixed::rk4>(astro::presets::binary(), .01);
    const io::hdf5 saved_run(file.string());
    saved_run.write(sim.run(.1));
    const auto history = saved_run.read();
    const plots::measurements saved{io::hdf5_reader<>(file)};
    EXPECT_EQ(saved.total_energy().front(), -.125);
    EXPECT_THROW((void)plots::trajectory::xy<units::au>(history), std::invalid_argument);
    EXPECT_EQ(history.frame_count(), 11u);
    saved_run.record(sim, .1, {}, {.overwrite = true});
    EXPECT_EQ(saved_run.read().time(0), history.time(10));
}
#endif

TEST(Stage19, SeparateRuntimeAndPhysicalClocks)
{
    using namespace astro;
    auto binary = presets::binary();
    bench benchmark(binary, {.trials = 1, .warmup = 0, .save_interval = .02});
    benchmark.against<fixed::leapfrog>(.025).against<fixed::rk4>(.01);
    auto results = benchmark.run(.1);
    plots::comparison data(results);
    const auto dashboard = plots::matrix(
        {{data.energy_vs_runtime(), data.error_vs_runtime()}, {data.error_vs_time(), data.cost_vs_error()}});
    for (const auto &pane : dashboard.figures())
    {
        EXPECT_EQ(pane.lines().size(), 2u);
    }
    const auto errors = plots::figure::xy().line(data.time(), data.energy_error());
    EXPECT_EQ(errors.lines().size(), 2u);
    auto elapsed = plots::figure::xy();
    for (const auto &run : data)
    {
        EXPECT_EQ(run.elapsed().size(), run.total_energy().size());
        EXPECT_EQ(run.time().size(), run.sampled_energy().size());
        elapsed.line(run.elapsed(), run.total_energy()).tooltip(run.epochs());
    }
    const auto cost = plots::figure::xy().scatter(data.runtime(), data.peak_energy_error());
    EXPECT_EQ(cost.lines().size(), 1u);
}

TEST(Stage19, FramesAndUnits)
{
    using namespace astro;
    namespace path = plots::trajectory;
    auto binary = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)},
                                  units::astronomical);
    auto sim = make_sim<fixed::leapfrog>(std::move(binary), hours(1));
    const auto history = sim.run(hours(5));
    const auto relative = path::frame(history, history.ids()[0]);
    const auto fig = path::xy<units::kilometer>(relative);
    const auto &[name, x, y, z] = *fig.lines()[1];
    EXPECT_NEAR(x.front(), 299195741.4, 1e-5);
    EXPECT_EQ(x.unit(), "km");
    const auto centered = path::frame(history, path::origin::barycentric);
    EXPECT_EQ(path::xyz(centered).lines().size(), 2u);
    EXPECT_EQ(relative.velocity(0, history.ids()[0]), (astro::vec3<double>{}));
    EXPECT_EQ(sim.solver().get_nstep(), 5u);
}

TEST(Stage19, OrdinaryComparisonUsesIndependentClocks)
{
    using namespace astro;
    const auto binary = presets::binary();
    auto lf = make_sim(binary, fixed::leapfrog(.01));
    auto dp = make_sim(binary, adaptive::dopri54(.02, {.rtol = 1e-10, .atol = 1e-12}));
    const std::array histories{lf.run(1.), dp.run(1.), lf.run(1.)};
    plots::comparison compare(histories);
    const auto paths = compare.xy();
    const auto energy = compare.energy_error();
    EXPECT_EQ(paths.lines().size(), 6u);
    EXPECT_EQ(energy.lines().size(), 3u);
    const auto &[label, time, values, z] = *energy.lines()[1];
    EXPECT_EQ(time.size(), histories[1].frame_count());
    plots::comparison pair(histories[0], histories[1]);
    EXPECT_THROW((void)pair.reference(histories[0]).position_error(), std::invalid_argument);
    EXPECT_THROW(pair.xy().animate(), std::invalid_argument);
    const auto ecc = pair.eccentricity(histories[0].ids()[0], histories[0].ids()[1]);
    EXPECT_EQ(ecc.lines().size(), 2u);
    const auto spatial = pair.xyz();
    EXPECT_EQ(spatial.lines().size(), 4u);
    plots::comparison named;
    named.add("First", histories[0]).add("Second", histories[1]);
    EXPECT_THROW(named.add("First", histories[2]), std::invalid_argument);
    const auto drift = named.angular_momentum_error();
    EXPECT_EQ(drift.lines().size(), 2u);
}

/// Runs in different physical scales cannot share axes, whichever way they are added.
TEST(Stage19, ComparisonRejectsDifferentUnits)
{
    using namespace astro;
    const auto record = [](const unit_system &scales) {
        const auto binary =
            presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)}, scales);
        return make_sim(binary, fixed::leapfrog(hours(1))).run(hours(2));
    };
    /* Both label their axes "L0" and "T0", so only the scales can tell them apart. */
    const auto close = record(units::normalized(au(1), solar_masses(1)));
    const auto wide = record(units::normalized(au(2), solar_masses(1)));
    const auto plain = make_sim(presets::binary(), fixed::leapfrog(.01)).run(.02);
    plots::comparison compare(close);
    EXPECT_NO_THROW(compare.add("Same", close));
    EXPECT_THROW(compare.add("Wide", wide), std::invalid_argument);
    EXPECT_THROW(compare.reference(wide), std::invalid_argument);
    EXPECT_THROW(compare.add("Plain", plain), std::invalid_argument);
}

TEST(Stage19, ReferenceComparisonUsesMatchingClocks)
{
    using namespace astro;
    const auto binary = presets::binary();
    const auto a = make_sim(binary, fixed::leapfrog(.01)).run(1.);
    const auto b = make_sim(binary, fixed::rk4(.01)).run(1.);
    plots::comparison pair(a, b);
    pair.reference(a);
    const auto error = pair.position_error();
    EXPECT_EQ(error.lines().size(), 1u);
    const auto velocity = pair.velocity_error();
    EXPECT_EQ(velocity.lines().size(), 1u);
    EXPECT_NO_THROW(pair.xy().animate());
}

TEST(Stage19, SolversWithOneSaveIntervalShareAClock)
{
    using namespace astro;
    const auto binary = presets::binary();
    const auto lf = make_sim(binary, fixed::leapfrog(.01))
                        .run(3., {.save = every(.1)});
    const auto dp =
        make_sim(binary, adaptive::dopri54(.01, {.rtol = 1e-9, .atol = 1e-12})).run(3., {.save = every(.1)});
    ASSERT_EQ(lf.frame_count(), dp.frame_count());
    bool identical = true;
    for (std::size_t i = 0; i < lf.frame_count(); ++i)
    {
        identical &= lf.time(i) == dp.time(i);
    }
    ASSERT_FALSE(identical) << "The regression needs timestamps that differ by roundoff";
    plots::matrix panes({plots::trajectory::xy(lf), plots::trajectory::xy(dp)});
    ASSERT_NO_THROW(panes.animate());
    EXPECT_EQ(panes.at(0, 1).times().back(), 3);
}

TEST(Stage19, SinglePrecisionBenchmarksShareAClock)
{
    using namespace astro;
    particle::particle_batch<float> bodies;
    bodies.add({"A", .5f, 0, {.5f, 0, 0}, {0, .5f, 0}});
    bodies.add({"B", .5f, 0, {-.5f, 0, 0}, {0, -.5f, 0}});
    constexpr methods sweep{integrators{integrator::leapfrog, integrator::dopri54}, steps{.01}, tolerances{1e-5}};
    bench<float> compare(bodies, sweep, {.trials = 1, .warmup = 0, .save_interval = .1});
    const auto results = compare.run(3.);
    const plots::comparison data(results);
    ASSERT_NO_THROW((void)data.time());
    const auto errors = data.energy_error();
    EXPECT_EQ(errors.members().size(), 2u);
}

TEST(Stage19, VelocityUnitNeedsLengthAndTime)
{
    using plots::detail::velocity_unit;
    EXPECT_EQ(velocity_unit({.length = "km", .mass = "kg", .time = "s"}), "km/s");
    EXPECT_EQ(velocity_unit({.length = "km", .mass = "", .time = "s"}), "km/s");
    EXPECT_EQ(velocity_unit({.length = "", .mass = "kg", .time = "s"}), "");
    EXPECT_EQ(velocity_unit({.length = "km", .mass = "kg", .time = ""}), "");
}
