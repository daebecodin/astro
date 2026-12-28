#include "astro.h"
#include "io.h"
#include <sstream>
#include "core/analysis/physical.h"
#include "core/ode/ode.h"
#include "core/simulation/simulation.h"
#include "io/hdf5/hdf5_reader.h"
#include "io/hdf5/hdf5_writer.h"
#include "units/system/normalization.h"

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <thread>

#ifndef _WIN32
#include <fcntl.h>
#include <sys/file.h>
#include <unistd.h>
#endif

/* Most tests use double. This builds every member for float as well. */
template class io::hdf5_reader<float>;

namespace
{
using namespace astro;
using Id = particle::particle_id;

template <typename real> class ReaderTest : public ::testing::Test
{
  protected:
    std::filesystem::path file =
        std::filesystem::temp_directory_path() / ("astro-reader-" + std::to_string(std::random_device{}()) + ".h5");
    const std::array<Id, 2> ids{Id{9}, Id{2}};

    void TearDown() override
    {
        std::filesystem::remove(file);
    }

    void manual(std::size_t frames)
    {
        io::hdf5_writer<real> writer(file, {.compression = 1});
        writer.initialize(ids, false);
        ode::state<real> state;
        state.resize(2);
        for (std::size_t i = 0; i < frames; ++i)
        {
            state.pos.x[0] = i;
            state.pos.z[1] = 2 * i;
            writer.append(i, state);
        }
        writer.close();
    }

    auto system()
    {
        particle::particle_batch<real> bodies(units::normalized());
        bodies.add({"A", 0, 1, {1, 0, 0}, {0, 1, 0}});
        bodies.add({"B", 0, 2, {2, 0, 0}, {0, 2, 0}});
        return nbody::make_system(bodies, {.softening = 0.25});
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(ReaderTest, Scalars);

using FileTest = ReaderTest<double>;

TEST_F(FileTest, CreatesAndReusesAnExactRecording)
{
    const io::hdf5 recording(file);
    EXPECT_FALSE(recording.exists());
    const auto source = system();
    const auto original = make_sim(source, fixed::leapfrog(.125));
    recording.run(original, {.duration = .3});
    EXPECT_EQ(original.time(), 0) << "The simulation itself stays where it is";
    EXPECT_FALSE(std::filesystem::exists(io::detail::partial_path(file)));
    const auto reused = recording.read();
    ASSERT_EQ(reused.frame_count(), 4u);
    EXPECT_DOUBLE_EQ(reused.time(3), .3);
    const auto modified = std::filesystem::last_write_time(file);
    recording.run(original, {.duration = .3});
    EXPECT_EQ(std::filesystem::last_write_time(file), modified);

    const auto sim = make_sim(recording.load(), adaptive::dopri54(.01, {.rtol = 1e-10, .atol = 1e-12}));
    EXPECT_EQ(sim.time(), 0);
    EXPECT_EQ(sim.softening(), .25);
    EXPECT_EQ(make_sim(recording.load({.index = 3}), fixed::rk4(.1)).time(), .3);

    /* A file prints the same text as the trajectory that it holds. */
    std::ostringstream from_file, from_memory;
    io::print(recording, {.output = &from_file});
    io::print(recording, {.index = 3, .format = {.output = &from_file}});
    io::print(reused, {.output = &from_memory});
    io::print(reused, 3, {.output = &from_memory});
    EXPECT_EQ(from_file.str(), from_memory.str());
    EXPECT_TRUE(from_file.str().contains("Recorded frames     4"));
    EXPECT_TRUE(from_file.str().contains("Frame 3"));
}

/** HDF5 prints a long list for every failure and hides the reason. The exception must name it instead. */
TEST_F(FileTest, SaysWhyAFileCannotBeUsed)
{
    const io::hdf5 recording(file);
    const auto code = [](auto &&action) {
        try
        {
            action();
        }
        catch (const std::filesystem::filesystem_error &error)
        {
            return error.code();
        }
        return std::error_code{};
    };
    testing::internal::CaptureStderr();
    EXPECT_EQ(code([&] { (void)recording.read(); }), std::errc::no_such_file_or_directory);
    EXPECT_EQ(code([&] { io::hdf5(file / "run.h5").write(presets::binary()); }), std::errc::no_such_file_or_directory);
    recording.write(presets::binary());
    EXPECT_EQ(code([&] { recording.write(presets::binary()); }), std::errc::file_exists);
    EXPECT_EQ(recording.load().particles.size(), 2u);

    std::ofstream(file) << "text";
    EXPECT_THROW((void)recording.read(), HighFive::FileException);
    HighFive::File(file.string(), HighFive::File::Overwrite).createGroup("trajectory");
    EXPECT_EQ(common::capture_failure([&] { (void)recording.read(); }), file.string() + " is not an Astro recording");
    EXPECT_EQ(testing::internal::GetCapturedStderr(), "");
}

/** These writes fail after the file was created. Files that existed before must stay. */
TEST_F(FileTest, FailedWritesLeaveNoPartialFile)
{
    const io::hdf5 recording(file);
    auto sim = make_sim(presets::binary(), fixed::leapfrog(.01));
    const auto history = sim.run(.1);
    auto broken = history;
    auto run = *history.metadata();
    ++run.samples;
    broken.set_metadata(run);
    EXPECT_THROW(recording.write(broken), std::invalid_argument);
    EXPECT_FALSE(recording.exists());
    EXPECT_THROW(recording.write(particle::particle_batch<>(units::si)), std::invalid_argument);
    EXPECT_FALSE(recording.exists());

    recording.write(history);
    EXPECT_THROW(recording.write(broken), std::filesystem::filesystem_error);
    const io::hdf5_reader<> reader(file);
    EXPECT_THROW(recording.write(broken, {.overwrite = true}), std::invalid_argument);
    EXPECT_EQ(recording.read().frame_count(), history.frame_count()) << "The previous file stays";
    EXPECT_FALSE(std::filesystem::exists(io::detail::partial_path(file)));

    /* The new file replaces the name only, so an open reader keeps the old contents. */
    recording.write(sim.run(.05), {.overwrite = true});
    EXPECT_EQ(recording.read().frame_count(), 6u);
    EXPECT_EQ(reader.frame(10).time, history.time(10));
}

/** The name of a file can be a link, and its permissions can forbid any change. */
TEST_F(FileTest, OverwritingRespectsLinksAndPermissions)
{
    const auto link = file.parent_path() / (file.stem().string() + "-link.h5");
    const io::hdf5 recording(file), linked(link);
    recording.write(presets::binary());
    std::filesystem::create_symlink(file, link);
    linked.run(make_sim(presets::binary(), fixed::leapfrog(.01)), {.duration = .1, .overwrite = true});
    EXPECT_TRUE(std::filesystem::is_symlink(link));
    EXPECT_EQ(recording.read().frame_count(), 11u);
    std::filesystem::remove(link);

    using std::filesystem::perms;
    std::filesystem::permissions(file, perms::owner_read);
    if (!std::fstream(file, std::ios::in | std::ios::out)) /* An administrator can write anyway. */
    {
        EXPECT_THROW(recording.write(presets::binary(), {.overwrite = true}), std::filesystem::filesystem_error);
        EXPECT_EQ(recording.read().frame_count(), 11u);
    }
    std::filesystem::permissions(file, perms::owner_all);
}

/** The same options find the saved run again. Any other choice of frames is another recording. */
TEST_F(FileTest, RecognizesARunByItsSampling)
{
    const io::hdf5 recording(file);
    const auto sim = make_sim(presets::binary(), fixed::leapfrog(.01));
    const auto ids = sim.system().particles().ids();
    const auto problem = [&](const run_options &sampling) {
        const auto error = common::capture_failure([&] { recording.run(sim, {.duration = 1, .sampling = sampling}); });
        return error.value_or("none");
    };
    const std::vector<run_options> choices{{},
                                           {.save = every_steps(2)},
                                           {.save = every(.1)},
                                           {.save = at_times({.2, .7})},
                                           {.particles = {ids[1], ids[0]}},
                                           {.final = false},
                                           {.diagnostics = {.save_every = 5}},
                                           {.diagnostics = {.save_every = 5, .timesteps = false}}};
    for (const auto &saved : choices)
    {
        recording.run(sim, {.duration = 1, .sampling = saved, .overwrite = true});
        const auto modified = std::filesystem::last_write_time(file);
        for (const auto &wanted : choices)
        {
            EXPECT_TRUE(problem(wanted).contains(saved == wanted ? "none" : "holds a run"));
        }
        EXPECT_EQ(std::filesystem::last_write_time(file), modified);
    }

    /* Without step data, the choice of its columns has no effect. */
    recording.run(sim, {.duration = 1, .overwrite = true});
    EXPECT_EQ(problem({.diagnostics = {.timesteps = false}}), "none");

    /* A file without its complete start could never be recognized, so it is not even created. */
    const auto modified = std::filesystem::last_write_time(file);
    for (const run_options &sampling :
         {run_options{.save_velocities = false}, {.initial = false}, {.particles = {ids[0]}}})
    {
        EXPECT_TRUE(problem(sampling).contains("complete start"));
        EXPECT_THROW(recording.run(sim, {.duration = 1, .sampling = sampling, .overwrite = true}),
                     std::invalid_argument);
    }
    EXPECT_EQ(std::filesystem::last_write_time(file), modified);
}

/** Full steps end before or after the requested time, so the duration alone cannot identify them. */
TEST_F(FileTest, RecognizesARunByItsEndpoint)
{
    using enum endpoint;
    const io::hdf5 recording(file);
    const auto sim = make_sim(system(), fixed::leapfrog(.125));
    for (const auto saved : {exact, fixed_step_before, fixed_step_after})
    {
        recording.run(sim, {.duration = .3, .sampling = {.endpoint = saved}, .overwrite = true});
        for (const auto wanted : {exact, fixed_step_before, fixed_step_after})
        {
            const auto error = common::capture_failure(
                [&] { recording.run(sim, {.duration = .3, .sampling = {.endpoint = wanted}}); });
            EXPECT_EQ(error.has_value(), saved != wanted);
        }
    }
}

#ifndef _WIN32
/** HDF5 locks a file while it writes. Reading waits a moment, and then says what the problem is. */
TEST_F(FileTest, WaitsForALockedFile)
{
    const io::hdf5 recording(file);
    recording.write(presets::binary());
    const auto lock = ::open(file.c_str(), O_RDWR);
    ASSERT_EQ(::flock(lock, LOCK_EX), 0);
    const auto refused = common::capture_failure([&] { (void)recording.read(); });
    EXPECT_TRUE(refused.value_or("").contains("Another program is writing to the file"));

    std::thread other([&] {
        std::this_thread::sleep_for(std::chrono::milliseconds(60));
        ::close(lock);
    });
    EXPECT_NO_THROW((void)recording.read());
    other.join();
}
#endif

/** A run that fails after some steps keeps them under its temporary name and never touches the old file. */
TEST_F(FileTest, UnfinishedRunsKeepTheirFramesAndTheOldFile)
{
    particle::particle_batch<double> bodies(units::normalized());
    bodies.add({"A", 1, 0, {-1, 0, 0}, {1, 0, 0}});
    bodies.add({"B", 1, 0, {1, 0, 0}, {-1, 0, 0}});
    const auto collision = make_sim(bodies, fixed::euler(1));
    const auto good = make_sim(presets::binary(), fixed::leapfrog(.01));
    const io::hdf5 recording(file), partial(io::detail::partial_path(file));

    EXPECT_THROW(recording.run(collision, {.duration = 5}), std::domain_error);
    EXPECT_FALSE(recording.exists());
    ASSERT_TRUE(partial.exists());
    EXPECT_EQ(partial.read().frame_count(), 2u);
    EXPECT_TRUE(partial.read().metadata()->interrupted);

    /* Only `overwrite` gives up these frames, for write() as well. */
    const auto refused = common::capture_failure([&] { recording.run(good, {.duration = 1}); });
    EXPECT_TRUE(refused.value_or("").contains("An earlier write was stopped")) << "The message says what to do";
    EXPECT_THROW(recording.write(bodies), std::filesystem::filesystem_error);
    EXPECT_EQ(partial.read().frame_count(), 2u);
    recording.run(good, {.duration = 1, .overwrite = true});
    EXPECT_FALSE(partial.exists());

    EXPECT_THROW(recording.run(collision, {.duration = 5, .overwrite = true}), std::domain_error);
    EXPECT_EQ(recording.read().frame_count(), 101u);
    EXPECT_NO_THROW(recording.run(good, {.duration = 1})) << "The finished run is still there";
    std::filesystem::remove(io::detail::partial_path(file));

    /* Under its real name, an unfinished run is refused as well. */
    nbody::trajectory<double> interrupted = make_sim(bodies, fixed::euler(1)).run(1);
    auto summary = *interrupted.metadata();
    summary.interrupted = true;
    interrupted.set_metadata(summary);
    recording.write(interrupted, {.overwrite = true});
    EXPECT_THROW(recording.run(collision, {.duration = 1}), std::invalid_argument);
}

/** A double run must not end up with the rounded results of a float run. */
TEST_F(FileTest, NumberTypesAreDifferentRuns)
{
    const io::hdf5 recording(file);
    const auto run = [&]<class R>(R step) {
        particle::particle_batch<R> bodies(units::normalized());
        bodies.add({"A", 1, 0, {1, 0, 0}, {0, .5, 0}});
        bodies.add({"B", 1, 0, {-1, 0, 0}, {0, -.5, 0}});
        recording.run(make_sim(bodies, nbody::method<ode::ode_leapfrog<R>>(step)), {.duration = 1});
    };
    run(.125f);
    EXPECT_NO_THROW(run(.125f));
    EXPECT_THROW(run(.125), std::invalid_argument);
}

TEST_F(FileTest, RejectsConflictsWithoutReplacingTheFile)
{
    const io::hdf5 recording(file.string());
    const auto binary = presets::binary();
    const auto method = fixed::leapfrog(.01);
    const auto sim = make_sim(binary, method);
    recording.run(sim, {.duration = 20});
    const auto modified = std::filesystem::last_write_time(file);
    const auto refuse = [&](const auto &other, std::string_view reason, double duration = 20) {
        const auto error = common::capture_failure([&] { recording.run(other, {.duration = duration}); });
        EXPECT_TRUE(error.value_or("").contains(reason)) << error.value_or("accepted");
    };
    refuse(sim, "another duration", 21);
    refuse(make_sim(binary, fixed::rk4(.01)), "another integrator");
    refuse(make_sim(binary, fixed::leapfrog(.02)), "other solver settings");
    refuse(make_sim(initial_conditions{binary, 0, {.softening = .01}}, method), "gravity settings");
    refuse(make_sim(initial_conditions{binary, 1}, method), "another start time");
    refuse(make_sim(presets::binary({"A", .5}, {"B", .5}, {.semi_major_axis = 2}), method), "other positions");
    refuse(make_sim(presets::binary({"A", .5}, {"C", .5}), method), "other particles");

    /* Only the velocity of the first particle differs. */
    const auto &[positions, velocities] = binary.initial_state();
    auto faster = particle::particle_batch<double>::restore(binary.resolved_units(), binary.ids(), [&](std::size_t i) {
        const auto speed = i == 0 ? 2 * velocities.at(i) : velocities.at(i);
        return particle::particle<double>{binary.names()[i], binary.masses()[i], binary.radii()[i], positions.at(i),
                                          speed};
    });
    refuse(make_sim(faster, method), "or velocities");
    EXPECT_NO_THROW(recording.run(sim, {.duration = 20}));
    EXPECT_EQ(std::filesystem::last_write_time(file), modified);
}

TEST_F(FileTest, ChecksPhysicalDurationAndAdaptiveTolerances)
{
    const io::hdf5 recording(file);
    const auto binary = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)},
                                        units::astronomical);
    const auto sim = make_sim(binary, adaptive::dopri54({.dt = hours(1), .rtol = 1e-9, .atol = 1e-12}));
    recording.run(sim, {.duration = days(1)});
    EXPECT_NO_THROW(recording.run(sim, {.duration = hours(24)}));
    const auto different = make_sim(binary, adaptive::dopri54({.dt = hours(1), .rtol = 1e-8, .atol = 1e-12}));
    EXPECT_THROW(recording.run(different, {.duration = days(1)}), std::invalid_argument);
}

TEST_F(FileTest, OversizedInitialStepCannotHideADifferentDuration)
{
    const io::hdf5 recording(file);
    const auto check = [&](const auto &method) {
        const auto sim = make_sim(presets::binary(), method);
        recording.run(sim, {.duration = 1, .overwrite = true});
        EXPECT_THROW(recording.run(sim, {.duration = 2}), std::invalid_argument);
        EXPECT_NO_THROW(recording.run(sim, {.duration = 1}));
    };
    check(fixed::leapfrog(1e14));
    check(adaptive::dopri54(1e14));
}

TEST_F(FileTest, ZeroStepRecordingNeverSatisfiesADuration)
{
    const io::hdf5 recording(file.string());
    auto sim = make_sim(presets::binary(), fixed::leapfrog(1e14));
    const auto history = sim.run(1, {.endpoint = ode::endpoint::fixed_step_nearest});
    ASSERT_EQ(history.frame_count(), 1u);
    recording.write(history);
    EXPECT_THROW(recording.run(sim, {.duration = 1}), std::invalid_argument);
}

/// Full steps reproduce the accumulated endpoint of recordings made before solves landed on the target.
TEST_F(FileTest, ReusesARecordingThatStopsWithinRoundoff)
{
    const io::hdf5 recording(file.string());
    const auto sim = make_sim(presets::binary(), fixed::leapfrog(.01));
    recording.run(sim, {.duration = 3, .sampling = {.endpoint = ode::endpoint::fixed_step_nearest}});
    const auto history = recording.read();
    ASSERT_NE(history.time(history.frame_count() - 1), 3);
    EXPECT_NO_THROW(recording.run(sim, {.duration = 3}));
    EXPECT_THROW(recording.run(sim, {.duration = 3.01}), std::invalid_argument);
}

/// Coincident bodies fail on the first force evaluation, so a file error proves that no step ran.
TEST_F(FileTest, UnusablePathFailsBeforeIntegrating)
{
    particle::particle_batch<double> bodies(units::normalized());
    bodies.add({"A", 1, 0, {1, 0, 0}, {}});
    bodies.add({"B", 1, 0, {1, 0, 0}, {}});
    const auto method = fixed::leapfrog(.01);
    const auto broken = make_sim(bodies, method);
    const io::hdf5 missing(file / "missing.h5");
    EXPECT_THROW(missing.run(broken, {.duration = 1}), std::filesystem::filesystem_error);
    EXPECT_FALSE(missing.exists());

    /* A run without a single step leaves nothing, so the next attempt needs no `overwrite`. */
    const io::hdf5 recording(file);
    EXPECT_THROW(recording.run(broken, {.duration = 1}), std::domain_error);
    EXPECT_FALSE(recording.exists());
    recording.run(make_sim(presets::binary(), method), {.duration = 1});
    EXPECT_EQ(recording.read().frame_count(), 101u);
}

TEST_F(FileTest, DistinguishesInitialConditionsFromACompletedRecording)
{
    const io::hdf5 recording(file);
    const auto binary = presets::binary();
    recording.write(binary);
    const auto sim = make_sim(recording.load(), fixed::leapfrog(.01));
    EXPECT_EQ(sim.time(), 0);
    EXPECT_THROW(recording.run(sim, {.duration = 20}), std::invalid_argument);
    EXPECT_EQ(recording.read().frame_count(), 1u);
}

TYPED_TEST(ReaderTest, DiagnosticRangesUseSampleIndicesAndPreserveCounts)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    nbody::recorder<real> capture({.save = nbody::every_steps(10), .diagnostics = {.save_every = 2}});
    io::hdf5_writer<real> writer(this->file, {.compression = 1});
    sim.record_steps(12, capture, writer);
    writer.close();

    io::hdf5_reader<double> reader(this->file);
    ASSERT_TRUE(reader.has_diagnostics());
    EXPECT_EQ(reader.frame_count(), 3u);
    EXPECT_EQ(reader.diagnostic_count(), 6u);
    const auto samples = reader.diagnostics(4, 2);
    const auto &[times, timesteps, evaluations, rejections] = samples;
    EXPECT_EQ(times, (std::vector<double>{1.25, 1.5}));
    EXPECT_EQ(timesteps, (std::vector<double>{0.125, 0.125}));
    EXPECT_EQ(evaluations, (std::vector<std::size_t>{10, 12}));
    EXPECT_EQ(rejections, (std::vector<std::size_t>{0, 0}));
    EXPECT_TRUE(reader.diagnostics(6, 0).times.empty());
    EXPECT_THROW((void)reader.diagnostics(6, 1), std::out_of_range);
    EXPECT_THROW((void)reader.diagnostics(1, std::numeric_limits<std::size_t>::max()), std::out_of_range);
    EXPECT_TRUE(reader.read(0, 3).diagnostics().times.empty());
    const auto history = reader.read();
    EXPECT_EQ(history.diagnostics().times, reader.diagnostics().times);
    EXPECT_EQ(history.diagnostic_settings().save_every, 2u);
}

TYPED_TEST(ReaderTest, PhysicalTimesAndUnitLabelsRoundTrip)
{
    using real = TypeParam;
    particle::particle_batch<real> bodies(units::astronomical);
    bodies.add({"Sun", 1});
    const auto source = nbody::make_system(bodies);
    auto sim = nbody::make_sim<ode::ode_rk4<real>>(source, hours(12));
    nbody::recorder<real> capture({.save = nbody::every(days(1))});
    io::hdf5_writer<real> writer(this->file);
    sim.record(days(1), capture, writer);
    sim.record(days(1), capture, writer);
    writer.close();

    io::hdf5_reader<real> reader(this->file);
    ASSERT_TRUE(reader.metadata());
    const auto &settings = *reader.metadata()->settings;
    EXPECT_EQ(settings.units, (nbody::unit_labels{"AU", "Msun", "yr"}));
    EXPECT_EQ(settings.gravity.G, units::astronomical.G());
    ASSERT_TRUE(settings.references);
    EXPECT_EQ(settings.references->mode, unit_system_mode::physical);
    const auto history = reader.read();
    const auto data = physical(history);
    EXPECT_NEAR(days(data.time(2)).value(), 2., 1e-6);
    EXPECT_EQ(data.position(0, Id{0}), meters(0, 0, 0));
    EXPECT_NEAR(solar_masses(data.mass(Id{0})).value(), 1., 1e-6);
    EXPECT_FALSE(reader.read(0, 1).has_physical_units());
    const auto centers = analysis::physical::center_of_mass(history);
    const auto &[epochs, values] = centers;
    EXPECT_NEAR(days(epochs.back()).value(), 2., 1e-6);
    EXPECT_EQ(values.back(), meters(0, 0, 0));
    EXPECT_EQ(settings.save_interval, static_cast<real>(1.0 / 365.25));
    EXPECT_EQ(reader.frame_count(), 3u);
}

TYPED_TEST(ReaderTest, OwnsSelectionsAcrossChunkBoundary)
{
    using Reader = io::hdf5_reader<TypeParam>;
    this->manual(4098);
    auto frame = Reader(this->file).frame(4096);
    auto path = Reader(this->file).path(Id{2}, 4095, 3);
    const auto &[time, positions, velocities] = frame;
    EXPECT_FALSE(velocities);
    EXPECT_EQ(time, 4096);
    EXPECT_EQ(positions.x[0], 4096);
    const auto &[epochs, coordinates] = path;
    EXPECT_EQ(epochs, (std::vector<TypeParam>{4095, 4096, 4097}));
    EXPECT_EQ(coordinates.z, (std::vector<TypeParam>{8190, 8192, 8194}));

    Reader reader(this->file);
    EXPECT_FALSE(reader.metadata());
    EXPECT_EQ(reader.position(4097, Id{2}).z, 8194);
    EXPECT_EQ(reader.path(Id{9}).positions.x.back(), 4097);
    auto history = reader.read(1, 4097);
    EXPECT_EQ(history.position(4096, Id{2}).z, 8194);
    ode::state<TypeParam> state;
    state.resize(2);
    history.append(4098, state);
    EXPECT_EQ(history.frame(4097).time, 4098);
}

TYPED_TEST(ReaderTest, AdaptiveMetadataAndSelectedColumns)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_gr15<real>(0.25));
    nbody::recorder<real> recorder({.save = nbody::at_times({0.125, 0.5, 1}),
                                    .particles = {Id{1}, Id{0}},
                                    .save_velocities = true,
                                    .initial = false,
                                    .final = false,
                                    .units = {.length = "km", .mass = "kg", .time = "s"}});
    io::hdf5_writer<real> writer(this->file);
    sim.record(0.5, recorder, writer);
    sim.record(0.5, recorder, writer);
    writer.close();

    io::hdf5_reader<real> reader(this->file);
    ASSERT_TRUE(reader.metadata());
    const auto &run = *reader.metadata();
    EXPECT_EQ(run.samples, 3u);
    EXPECT_EQ(run.counts.accepted, sim.solver().get_nstep());
    EXPECT_EQ(run.counts.evaluations, sim.solver().get_neval());
    EXPECT_EQ(run.end_time, 1);
    const auto &settings = *run.settings;
    ASSERT_TRUE(settings.adaptive);
    EXPECT_EQ(settings.adaptive->controller, "PRS23");
    EXPECT_EQ(settings.units.length, "km");
    EXPECT_EQ(settings.gravity.softening, 0.25);
    const auto &body = settings.particles[0];
    EXPECT_EQ(body.name, "B");
    EXPECT_EQ(body.radius, 2);
    EXPECT_EQ(settings.save_times, recorder.save_times());
    EXPECT_FALSE(settings.initial);
    EXPECT_EQ(reader.ids()[0], Id{1});
    EXPECT_EQ(reader.velocity(0, Id{1}).y, 2);
    EXPECT_EQ(reader.frame(1).velocities->y[1], 1);
    auto full = reader.read();
    EXPECT_EQ(full.metadata()->settings, run.settings);
    EXPECT_EQ(full.velocity(1, Id{1}).y, 2);
    auto part = reader.read(1, 1);
    EXPECT_FALSE(part.metadata());
    EXPECT_EQ(part.frame(0).time, 0.5);
    EXPECT_EQ(part.position(0, Id{1}).y, 1);
}

TYPED_TEST(ReaderTest, FixedSettingsAndPrecision)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.25));
    nbody::recorder<real> recorder({.save = nbody::every(0.125)});
    io::hdf5_writer<real> writer(this->file);
    writer.write(sim.record_steps(2, recorder));
    writer.close();
    io::hdf5_reader<double> reader(this->file);
    ASSERT_TRUE(reader.metadata());
    const auto &settings = *reader.metadata()->settings;
    EXPECT_FALSE(settings.adaptive);
    EXPECT_EQ(settings.save_interval, 0.125);
    EXPECT_EQ(reader.read().position(4, Id{1}).y, 1);
    if constexpr (std::same_as<real, double>)
    {
        EXPECT_THROW((void)io::hdf5_reader<float>(this->file), std::invalid_argument);
    }
}

/* These rules do not depend on the number type, so each one is checked once. */
using ReaderRules = ReaderTest<double>;

TEST_F(ReaderRules, RejectsDiagnosticCountInconsistentWithCompletedRun)
{
    nbody::simulation sim(system(), ode::ode_euler<double>(0.125));
    io::hdf5_writer<double> writer(file);
    writer.write(sim.run_steps(12, {.diagnostics = {.save_every = 2}}));
    writer.close();
    for (std::uint64_t every : {1, 100})
    {
        {
            HighFive::File stored(file.string(), HighFive::File::ReadWrite);
            stored.getGroup("diagnostics").getAttribute("save_every").write(every);
        }
        EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument);
    }
}

TEST_F(ReaderRules, RejectsMalformedDiagnosticValuesOnDemand)
{
    nbody::simulation sim(system(), ode::ode_euler<double>(0.125));
    auto reject = [&](const char *column, const auto &values) {
        io::hdf5_writer<double> writer(file, {.overwrite = true});
        writer.write(sim.run_steps(2, {.diagnostics = {.save_every = 1}}));
        writer.close();
        {
            HighFive::File stored(file.string(), HighFive::File::ReadWrite);
            stored.getDataSet(column).write(values);
        }
        io::hdf5_reader<double> reader(file);
        EXPECT_EQ(reader.diagnostics(1, 1).times.size(), 1u);
        EXPECT_THROW((void)reader.diagnostics(), std::invalid_argument);
        EXPECT_THROW((void)reader.read(), std::invalid_argument);
    };
    reject("diagnostics/evaluations", std::vector<std::uint64_t>{3, 2});
    reject("diagnostics/rejections", std::vector<std::uint64_t>{1, 0});
    reject("diagnostics/timestep", std::vector<double>{0, 1});
    reject("diagnostics/time", std::vector<double>{1, 1});
}

TEST_F(ReaderRules, GravityMethodRoundTripAndLegacyDefaults)
{
    using Reader = io::hdf5_reader<double>;
    particle::particle_batch<double> bodies(units::normalized());
    bodies.add({"A", 1, 0, {}, {}});
    auto system = nbody::make_system(bodies, {.gravity = nbody::gravity_solver::barnes_hut, .opening_angle = 0.375});
    nbody::simulation sim(system, ode::ode_gr15<double>(0.125));
    nbody::recorder<double> recorder;
    io::hdf5_writer<double> writer(file);
    sim.record_steps(1, recorder, writer);
    writer.close();

    auto run = Reader(file).metadata();
    ASSERT_TRUE(run);
    const auto &config = run->settings->gravity;
    EXPECT_EQ(config.gravity, nbody::gravity_solver::barnes_hut);
    EXPECT_EQ(config.opening_angle, 0.375);
    const auto remove = [&](const char *key) {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        stored.getGroup("gravity").deleteAttribute(key);
    };
    remove("solver");
    EXPECT_THROW((void)Reader(file), std::invalid_argument);
    remove("opening_angle");
    run = Reader(file).metadata();
    ASSERT_TRUE(run);
    EXPECT_EQ(run->settings->gravity.gravity, nbody::gravity_solver::direct);
}

TEST_F(ReaderRules, PhysicalReferencesRoundTripAndLegacyFiles)
{
    const auto scales = units::normalized(kilometers(12.5L), seconds(2.75L));
    particle::particle_batch<double> bodies(scales, {"A", 1});
    nbody::simulation sim(nbody::make_system(bodies), ode::ode_euler<double>(0.125));
    nbody::recorder<double> recorder;
    io::hdf5_writer<double> writer(file);
    sim.record(0.25, recorder, writer);
    writer.close();
    using Reader = io::hdf5_reader<double>;
    {
        Reader reader(file);
        const auto &refs = reader.metadata()->settings->references;
        ASSERT_TRUE(refs);
        EXPECT_EQ(refs->system(), scales);
    }
    const auto remove = [&](const char *key) {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        stored.getGroup(io::schema::units).deleteAttribute(key);
    };
    remove("mode");
    EXPECT_THROW((void)Reader(file), std::invalid_argument);
    for (const auto *key : {"meters", "gm", "seconds"})
    {
        remove(key);
    }
    EXPECT_FALSE(Reader(file).metadata()->settings->references);
}

TEST_F(ReaderRules, SolverFailurePreservesAcceptedFramesAndCounts)
{
    particle::particle_batch<double> bodies;
    bodies.add({"A", 1, 0, {-1, 0, 0}, {1, 0, 0}});
    bodies.add({"B", 1, 0, {1, 0, 0}, {-1, 0, 0}});
    auto system = nbody::make_system(bodies);
    for (bool continuing : {false, true})
    {
        nbody::simulation sim(system, ode::ode_euler<double>(1));
        nbody::recorder<double> recorder;
        io::hdf5_writer<double> writer(file, {.overwrite = true});
        if (continuing)
        {
            sim.record_steps(0, recorder, writer);
        }
        EXPECT_THROW(sim.record_steps(2, recorder, writer), std::domain_error);
        writer.close();

        auto history = io::hdf5_reader<double>(file).read();
        ASSERT_TRUE(history.metadata());
        const auto &run = *history.metadata();
        EXPECT_EQ(run.samples, 2u);
        EXPECT_EQ(run.counts.accepted, 1u);
        EXPECT_EQ(run.end_time, 1);
        EXPECT_EQ(history.frame(1).positions.x[0], 0);
    }
}

TEST_F(ReaderRules, RejectsInvalidNumericalMetadata)
{
    nbody::simulation sim(system(), ode::ode_gr15<double>(0.25));
    nbody::recorder<double> recorder;
    auto history = sim.record_steps(1, recorder);
    auto reject = [&](const char *group, const char *key, auto value) {
        io::hdf5_writer<double>(file, {.overwrite = true}).write(history);
        {
            HighFive::File stored(file.string(), HighFive::File::ReadWrite);
            stored.getGroup(group).getAttribute(key).write(value);
        }
        EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument);
    };
    reject("gravity", "G", -1.);
    reject("gravity", "opening_angle", -1.);
    reject("gravity", "solver", std::string("Unknown"));
    reject("recording", "save_every", std::uint64_t{0});
    reject("statistics", "end_time", -2.);
    reject("statistics", "start_time", std::numeric_limits<double>::quiet_NaN());
    reject("solver", "initial_dt", 0.);
    reject("solver", "rtol", -1.);
    reject("solver", "min_dt", 2.);
}

TEST_F(ReaderRules, RejectsMalformedDimensionsAndSchema)
{
    manual(2);
    {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        stored.getDataSet("trajectory/position/z").resize({1, 2});
    }
    EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument);
    {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        stored.getDataSet("trajectory/position/z").resize({2, 2});
        stored.getAttribute("schema_version").write(42u);
    }
    EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument);

    /* Settings without the run summary they belong to. */
    for (const auto *setting :
         {"solver", "recording", "gravity", "units", "particles/name", "particles/mass", "particles/radius"})
    {
        std::filesystem::remove(file);
        manual(2);
        EXPECT_FALSE(io::hdf5_reader<double>(file).metadata());
        HighFive::File(file.string(), HighFive::File::ReadWrite).createGroup(setting);
        EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument) << setting;
    }
}

TEST_F(ReaderRules, RejectsDuplicateTimesAndIds)
{
    manual(4097);
    {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        const double duplicate = 4095;
        stored.getDataSet("trajectory/time").select({4096}, {1}).write_raw(&duplicate);
    }
    {
        io::hdf5_reader<double> reader(file);
        EXPECT_THROW((void)reader.read(), std::invalid_argument);
        EXPECT_THROW((void)reader.path(Id{9}, 4095, 2), std::invalid_argument);
    }
    {
        HighFive::File stored(file.string(), HighFive::File::ReadWrite);
        stored.getDataSet("particles/id").write(std::vector<std::uint64_t>{9, 9});
    }
    EXPECT_THROW((void)io::hdf5_reader<double>(file), std::invalid_argument);
}

TEST_F(ReaderRules, EmptyRecordingsHaveNoFramesOrDiagnostics)
{
    manual(0);
    io::hdf5_reader<double> reader(file);
    EXPECT_EQ(reader.read().frame_count(), 0u);
    EXPECT_TRUE(reader.path(Id{2}).times.empty());
    EXPECT_THROW((void)reader.frame(0), std::out_of_range);
    EXPECT_THROW((void)reader.path(Id{3}), std::out_of_range);
    EXPECT_THROW((void)reader.velocity(0, Id{2}), std::logic_error);
    EXPECT_THROW((void)reader.read(1, 0), std::out_of_range);
    EXPECT_THROW((void)reader.read(0, std::numeric_limits<std::size_t>::max()), std::out_of_range);

    EXPECT_FALSE(reader.has_diagnostics());
    EXPECT_EQ(reader.diagnostic_count(), 0u);
    EXPECT_EQ(reader.diagnostic_settings().save_every, 0u);
    EXPECT_TRUE(reader.diagnostics().times.empty());
    EXPECT_THROW((void)reader.diagnostics(0, 1), std::out_of_range);
}

TEST_F(ReaderRules, RestoresSelectedDiagnosticsWithoutFrames)
{
    using options_type = nbody::diagnostic_options;
    for (const auto &options : {options_type{.save_every = 3, .timesteps = false, .rejections = false},
                                options_type{.save_every = 3, .evaluations = false, .rejections = false}})
    {
        nbody::simulation sim(system(), ode::ode_euler<double>(0.125));
        const auto history = sim.run_steps(
            8, {.save = nbody::every_steps(10), .initial = false, .final = false, .diagnostics = options});
        io::hdf5_writer<double>(file, {.overwrite = true}).write(history);

        io::hdf5_reader<double> reader(file);
        EXPECT_EQ(reader.frame_count(), 0u);
        EXPECT_EQ(reader.diagnostic_count(), 2u);
        EXPECT_EQ(reader.diagnostic_settings(), options);
        const auto restored = reader.read();
        EXPECT_EQ(restored.diagnostic_settings(), options);
        const auto &[times, timesteps, evaluations, rejections] = restored.diagnostics();
        const auto &expected = history.diagnostics();
        EXPECT_EQ(times, expected.times);
        EXPECT_EQ(timesteps, expected.timesteps);
        EXPECT_EQ(evaluations, expected.evaluations);
        EXPECT_TRUE(rejections.empty());
    }
}

/// Settings are saved before the first sample, both by a stream and by an export.
TEST_F(ReaderRules, EnabledDiagnosticsCanHaveZeroSamples)
{
    const nbody::run_options options{.diagnostics = {.save_every = 10}};
    const auto check = [&](auto save) {
        nbody::simulation sim(system(), ode::ode_euler<double>(0.125));
        io::hdf5_writer<double> writer(file, {.overwrite = true});
        save(sim, writer);
        writer.close();
        io::hdf5_reader<double> reader(file);
        EXPECT_TRUE(reader.has_diagnostics());
        EXPECT_EQ(reader.diagnostic_count(), 0u);
        EXPECT_TRUE(reader.diagnostics().times.empty());
        EXPECT_EQ(reader.read().diagnostic_settings().save_every, 10u);
    };
    check([&](auto &sim, auto &writer) {
        nbody::recorder<double> capture(options);
        sim.record_steps(1, capture, writer);
    });
    check([&](auto &sim, auto &writer) { writer.write(sim.run_steps(1, options)); });
}

/// Diagnostics added by hand keep their settings, whether they are streamed or exported.
TEST_F(ReaderRules, ManualDiagnosticsNeedNoRunMetadata)
{
    const nbody::diagnostic_options options{.save_every = 2, .rejections = false};
    const auto check = [&](auto save) {
        io::hdf5_writer<double> writer(file, {.overwrite = true});
        save(writer);
        writer.close();
        const auto history = io::hdf5_reader<double>(file).read();
        EXPECT_FALSE(history.metadata());
        EXPECT_EQ(history.diagnostic_settings(), options);
        EXPECT_EQ(history.diagnostics().times, (std::vector<double>{1}));
        EXPECT_EQ(history.diagnostics().evaluations, (std::vector<std::size_t>{2}));
    };
    check([&](auto &writer) {
        writer.initialize(ids, false);
        writer.append_diagnostic(1, 0.5, {.evaluations = 2}, options);
    });
    check([&](auto &writer) {
        nbody::trajectory<double> history(ids);
        history.append_diagnostic(1, 0.5, {.evaluations = 2}, options);
        writer.write(history);
    });
}
} // namespace

/** A damaged file can hold any ID. Loading it once needed 8 bytes for every number below the ID. */
TEST(InitialState, LoadsVeryLargeParticleIds)
{
    using namespace astro;
    const auto path =
        std::filesystem::temp_directory_path() / ("astro-large-id-" + std::to_string(std::random_device{}()) + ".h5");
    const io::hdf5 file(path);
    file.write(presets::binary());
    constexpr std::uint64_t large = std::uint64_t{1} << 62;
    HighFive::File(path.string(), HighFive::File::ReadWrite)
        .getDataSet("particles/id")
        .write(std::vector<std::uint64_t>{0, large});
    const auto bodies = file.load().particles;
    EXPECT_EQ(bodies.size(), 2u);
    EXPECT_EQ(bodies.slot_for({large}), 1u);
    std::filesystem::remove(path);
}

/** A recording keeps the selected order. The system it came from stored the same particles by ID. */
TEST(InitialState, RestartRestoresTheOrderOfTheSystem)
{
    using namespace astro;
    const auto path =
        std::filesystem::temp_directory_path() / ("astro-order-" + std::to_string(std::random_device{}()) + ".h5");
    const io::hdf5 file(path);
    const auto bodies = presets::binary();
    const auto ids = bodies.ids();
    auto sim = make_sim(bodies, fixed::leapfrog(.01));
    file.write(sim.run(.1, {.particles = {ids[1], ids[0]}}));
    const auto loaded = file.load().particles;
    EXPECT_TRUE(std::ranges::equal(loaded.ids(), ids));
    EXPECT_TRUE(std::ranges::equal(loaded.names(), bodies.names()));
    const auto &[positions, velocities] = loaded.initial_state();
    EXPECT_EQ(positions, bodies.initial_state().pos);
    EXPECT_EQ(velocities, bodies.initial_state().vel);
    std::filesystem::remove(path);
}

TEST(InitialState, RoundTripAndSelectedRestart)
{
    using namespace astro;
    const auto path =
        std::filesystem::temp_directory_path() / ("astro-restart-" + std::to_string(std::random_device{}()) + ".h5");
    const io::hdf5 file(path);
    particle_batch bodies(units::normalized(solar_masses(1), years(100'000)));
    bodies.add({"A", 1, 0, {1, 0, 0}, {0, .5, 0}});
    const auto removed = bodies.add({"Removed", 0});
    const auto last = bodies.add({"B", 1, 0, {-1, 0, 0}, {0, -.5, 0}});
    bodies.erase(removed);
    file.write(initial_conditions{bodies, years(100), {.softening = .01}});
    const auto loaded = file.load();
    EXPECT_EQ(loaded.particles.slot_for(last), 1u);
    auto sim = make_sim(loaded, adaptive::dopri54(years(100), {.rtol = 1e-10, .atol = 1e-12}));
    EXPECT_DOUBLE_EQ(sim.time(), .001);
    EXPECT_DOUBLE_EQ(sim.softening(), .01);
    const auto history = sim.run(years(1000), {.initial = false});
    file.write(history, {.overwrite = true});
    EXPECT_THROW((void)file.load(), std::invalid_argument);
    const auto resumed = make_sim(file.load({.index = 0}), fixed::leapfrog(years(10)));
    EXPECT_EQ(resumed.time(), history.time(0));
    file.write(sim.run(.01, {.save_velocities = false}), {.overwrite = true});
    EXPECT_THROW((void)file.load(), std::invalid_argument);
    file.write(bodies, {.overwrite = true});
    EXPECT_EQ(make_sim(file.load(), fixed::rk4(.01)).time(), 0);

    particle_batch physical(units::astronomical);
    physical.add({"A", 1, 0, {2, 0, 0}, {0, 1, 0}});
    file.write(initial_conditions{physical, 0, {.shift_to_barycentric_frame = true}}, {.overwrite = true});
    const auto restored = file.load();
    EXPECT_EQ(restored.particles.resolved_units(), units::astronomical);
    const auto &[positions, velocities] = restored.particles.initial_state();
    EXPECT_EQ(positions.at(0), (vec3<double>{}));
    EXPECT_EQ(velocities.at(0), (vec3<double>{}));
    std::filesystem::remove(path);
}

/** The epoch and the softening are plain numbers in the units of the file, so they need converting too. */
TEST(InitialState, LoadsInOtherUnits)
{
    using namespace astro;
    const auto path =
        std::filesystem::temp_directory_path() / ("astro-units-" + std::to_string(std::random_device{}()) + ".h5");
    const io::hdf5 file(path);
    const auto binary = presets::binary({"A", solar_masses(1), au(.01)}, {"B", solar_masses(.5)},
                                        {.semi_major_axis = au(2)}, units::astronomical);
    const initial_conditions start{binary, years(3), {.softening = au(.01)}};
    file.run(make_sim(start, fixed::leapfrog(days(1))), {.duration = days(5)});

    const auto state = file.load(units::si);
    EXPECT_EQ(state.particles.resolved_units(), units::si);
    auto native = make_sim(file.load(), fixed::leapfrog(days(1)));
    auto metric = make_sim(state, fixed::leapfrog(days(1)));
    EXPECT_NEAR(metric.time() / seconds(years(3)).value(), 1, 1e-14);
    EXPECT_NEAR(metric.softening() / meters(au(.01)).value(), 1, 1e-14);
    EXPECT_NEAR(state.particles.radii()[0] / meters(au(.01)).value(), 1, 1e-14);
    EXPECT_NEAR(state.particles.masses()[1] / kilograms(solar_masses(.5)).value(), 1, 1e-14);

    /* The same physics gives the same orbit. */
    native.solve(years(1));
    metric.solve(years(1));
    EXPECT_NEAR(metric.state().pos.x[0] / meters(au(native.state().pos.x[0])).value(), 1, 1e-10);

    const auto later = file.load(units::si, {.index = 5});
    EXPECT_NEAR(make_sim(later, fixed::leapfrog(days(1))).time() / seconds(years(3) + days(5)).value(), 1, 1e-14);
    const auto unchanged = file.load(units::astronomical);
    EXPECT_EQ(unchanged.particles.initial_state().pos, file.load().particles.initial_state().pos);

    file.write(presets::binary(), {.overwrite = true});
    EXPECT_THROW((void)file.load(units::si), std::invalid_argument) << "Plain numbers have no units to convert";
    std::filesystem::remove(path);
}
