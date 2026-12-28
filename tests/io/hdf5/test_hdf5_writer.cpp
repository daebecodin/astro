#include "core/ode/ode.h"
#include "core/simulation/simulation.h"
#include "io/hdf5.h"
#include "io/hdf5/hdf5_reader.h"
#include "io/hdf5/hdf5_writer.h"

#include <array>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <type_traits>
#include <utility>

namespace
{
using namespace astro;
using Id = particle::particle_id;
using File = HighFive::File;

static_assert(!std::is_copy_constructible_v<io::hdf5_writer<>>);
static_assert(std::is_move_constructible_v<io::hdf5_writer<>>);
static_assert(nbody::recording_storage<io::hdf5_writer<>, double>);

template <typename real> class WriterTest : public ::testing::Test
{
  protected:
    std::filesystem::path path =
        std::filesystem::temp_directory_path() / ("astro-writer-" + std::to_string(std::random_device{}()) + ".h5");
    const std::array<Id, 2> ids{Id{3}, Id{1}};

    void TearDown() override
    {
        std::filesystem::remove(path);
    }

    auto system()
    {
        particle::particle_batch<real> bodies;
        bodies.add({"A", 0, 0, {1, 0, 0}, {0, 1, 0}});
        bodies.add({"B", 0, 0, {2, 0, 0}, {0, 2, 0}});
        bodies.add({"C", 0, 0, {3, 0, 0}, {0, 3, 0}});
        return nbody::make_system(bodies);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(WriterTest, Scalars);

TYPED_TEST(WriterTest, DiagnosticDatasetsPreserveSelectionBeforeFirstSample)
{
    File file(this->path.string(), File::Excl);
    const HighFive::AtomicType<TypeParam> type;
    EXPECT_FALSE(io::detail::open_diagnostics(file, type));
    io::detail::create_diagnostics<TypeParam>(file, {.save_every = 7, .timesteps = false}, 4);
    const auto data = io::detail::open_diagnostics(file, type);
    ASSERT_TRUE(data);
    const auto &[save_every, times, timesteps, evaluations, rejections] = *data;
    EXPECT_EQ(save_every, 7u);
    EXPECT_EQ(io::detail::vector_length(times), 0u);
    EXPECT_FALSE(timesteps);
    EXPECT_TRUE(evaluations);
    EXPECT_TRUE(rejections);
    EXPECT_FALSE(file.exist("diagnostics/timestep"));
    EXPECT_EQ(file.getDataSet("diagnostics/evaluations").getDataType(), HighFive::AtomicType<std::uint64_t>());
}

TYPED_TEST(WriterTest, DiagnosticColumnsMustMatchTheirOwnTimeAxis)
{
    File file(this->path.string(), File::Excl);
    const HighFive::AtomicType<TypeParam> type;
    auto data = io::detail::create_diagnostics<TypeParam>(
        file, {.save_every = 2, .evaluations = false, .rejections = false}, 0);
    auto &[save_every, times, timesteps, evaluations, rejections] = data;
    times.resize({3});
    EXPECT_THROW(io::detail::open_diagnostics(file, type), std::invalid_argument);
    ASSERT_TRUE(timesteps);
    timesteps->resize({3});
    EXPECT_TRUE(io::detail::open_diagnostics(file, type));
    file.createDataSet("diagnostics/rejections", std::vector<TypeParam>(3));
    EXPECT_THROW(io::detail::open_diagnostics(file, type), std::invalid_argument);
}

TYPED_TEST(WriterTest, StreamsDiagnosticsAcrossChunksAndSegmentsWithoutFrames)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    auto reference = sim;
    nbody::run_options options{
        .save = nbody::every_steps(10000), .initial = false, .final = false, .diagnostics = {.save_every = 2}};
    nbody::recorder<real> capture(options);
    io::hdf5_writer<real> writer(this->path, {.compression = 4, .flush_on_record = false});
    sim.record_steps(8193, capture, writer);
    {
        File file(this->path.string(), File::ReadOnly);
        EXPECT_EQ(io::detail::vector_length(file.getDataSet("diagnostics/time")), 4096u);
    }
    sim.record_steps(5, capture, writer);
    writer.close();
    const auto history = reference.record_steps(8198, options);
    const auto &expected = history.diagnostics();
    File file(this->path.string(), File::ReadOnly);
    EXPECT_EQ(io::detail::vector_length(file.getDataSet("trajectory/time")), 0u);
    const auto &[times, timesteps, evaluations, rejections] = expected;
    EXPECT_EQ(file.getDataSet("diagnostics/time").read<std::vector<real>>(), times);
    EXPECT_EQ(file.getDataSet("diagnostics/timestep").read<std::vector<real>>(), timesteps);
    EXPECT_EQ(file.getDataSet("diagnostics/evaluations").read<std::vector<std::size_t>>(), evaluations);
    EXPECT_EQ(file.getDataSet("diagnostics/rejections").read<std::vector<std::size_t>>(), rejections);
}

TYPED_TEST(WriterTest, ExportsSelectedDiagnosticColumns)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    const auto history =
        sim.record_steps(9, {.diagnostics = {.save_every = 3, .evaluations = false, .rejections = false}});
    io::hdf5_writer<real> writer(this->path);
    writer.write(history);
    writer.close();
    File file(this->path.string(), File::ReadOnly);
    const auto data = io::detail::open_diagnostics(file, HighFive::AtomicType<real>());
    ASSERT_TRUE(data);
    EXPECT_EQ(io::detail::diagnostic_settings(*data), history.diagnostic_settings());
    const auto &[times, timesteps, evaluations, rejections] = history.diagnostics();
    EXPECT_EQ(file.getDataSet("diagnostics/time").read<std::vector<real>>(), times);
    EXPECT_EQ(file.getDataSet("diagnostics/timestep").read<std::vector<real>>(), timesteps);
}

TYPED_TEST(WriterTest, PreservesDiagnosticSettingsWithoutSamples)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    nbody::recorder<real> capture({.diagnostics = {.save_every = 10}});
    io::hdf5_writer<real> writer(this->path);
    sim.record_steps(1, capture, writer);
    writer.close();
    File file(this->path.string(), File::ReadOnly);
    const auto data = io::detail::open_diagnostics(file, HighFive::AtomicType<real>());
    ASSERT_TRUE(data);
    const auto &[save_every, times, timesteps, evaluations, rejections] = *data;
    EXPECT_EQ(save_every, 10u);
    EXPECT_EQ(io::detail::vector_length(times), 0u);
}

TYPED_TEST(WriterTest, ManualTrajectoryPreservesDiagnosticCadenceOnExport)
{
    nbody::trajectory<TypeParam> history(this->ids);
    const nbody::diagnostic_options options{.save_every = 2, .rejections = false};
    history.append_diagnostic(1, 0.5, {.evaluations = 2}, options);
    io::hdf5_writer<TypeParam> writer(this->path);
    writer.write(history);
    writer.close();
    const auto restored = io::hdf5_reader<TypeParam>(this->path).read();
    EXPECT_EQ(restored.diagnostic_settings(), options);
    EXPECT_EQ(restored.diagnostics().evaluations, history.diagnostics().evaluations);
    EXPECT_FALSE(restored.metadata());
}

TYPED_TEST(WriterTest, RejectsCounterRegressionAcrossFlushWithoutLosingSamples)
{
    io::hdf5_writer<TypeParam> writer(this->path);
    writer.initialize(this->ids, false);
    const nbody::diagnostic_options options{.save_every = 1};
    EXPECT_THROW(writer.append_diagnostic(1, 0, {}, {.save_every = 2}), std::invalid_argument);
    writer.append_diagnostic(1, 1, {.rejected = 1, .evaluations = 9}, options);
    writer.flush();
    EXPECT_THROW(writer.append_diagnostic(2, 1, {.rejected = 1, .evaluations = 8}, options), std::invalid_argument);
    EXPECT_THROW(writer.append_diagnostic(2, 1, {.rejected = 0, .evaluations = 10}, options), std::invalid_argument);
    writer.append_diagnostic(2, 1, {.rejected = 1, .evaluations = 10}, options);
    writer.close();
    auto samples = io::hdf5_reader<TypeParam>(this->path).diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = samples;
    EXPECT_EQ(evaluations, (std::vector<std::size_t>{9, 10}));
    EXPECT_EQ(rejections, (std::vector<std::size_t>{1, 1}));
}

TYPED_TEST(WriterTest, InterruptedRecordingPreservesEarlierSamples)
{
    using real = TypeParam;
    struct InterruptedWriter : io::hdf5_writer<real>
    {
        using io::hdf5_writer<real>::hdf5_writer;
        void append_diagnostic(real time, real dt, nbody::run_counts counts, const nbody::diagnostic_options &options)
        {
            if (counts.accepted == 2)
            {
                throw std::runtime_error("Interrupted before second diagnostic");
            }
            io::hdf5_writer<real>::append_diagnostic(time, dt, counts, options);
        }
    };
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    nbody::recorder<real> capture({.diagnostics = {.save_every = 1}});
    InterruptedWriter writer(this->path);
    EXPECT_THROW(sim.record_steps(3, capture, writer), std::runtime_error);
    writer.close();
    auto history = io::hdf5_reader<real>(this->path).read();
    ASSERT_TRUE(history.metadata());
    const auto &[settings, start, end, counts, samples, interrupted] = *history.metadata();
    EXPECT_TRUE(interrupted);
    EXPECT_EQ(counts.accepted, 2u);
    EXPECT_EQ(history.diagnostics().times.size(), 1u);
}

TYPED_TEST(WriterTest, DeferredCheckpointsKeepFramesAndStatisticsTogether)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    nbody::recorder<real> recorder({.save_velocities = true});
    io::hdf5_writer<real> writer(this->path, {.compression = 1, .flush_on_record = false});
    sim.record_steps(2, recorder, writer);
    sim.record_steps(3, recorder, writer);
    ASSERT_EQ(writer.frame_count(), 6u);
    {
        File file(this->path.string());
        EXPECT_EQ(file.getDataSet("trajectory/time").getElementCount(), 0u);
        EXPECT_FALSE(file.exist("statistics"));
    }

    auto moved = std::move(writer);
    moved.flush();
    moved.flush();
    {
        io::hdf5_reader<real> reader(this->path);
        ASSERT_TRUE(reader.metadata());
        EXPECT_EQ(reader.frame_count(), 6u);
        EXPECT_EQ(reader.metadata()->counts, recorder.metadata()->counts);
        EXPECT_EQ(reader.frame(5).time, sim.time());
    }
    sim.record_steps(2, recorder, moved);
    moved.close();
    auto history = io::hdf5_reader<real>(this->path).read();
    ASSERT_TRUE(history.metadata());
    EXPECT_EQ(history.frame_count(), 8u);
    EXPECT_EQ(history.metadata()->counts.accepted, 7u);
    EXPECT_EQ(history.frame(7).time, sim.time());
    EXPECT_EQ(history.velocity(7, history.ids()[1]).y, 2);
}

TYPED_TEST(WriterTest, DeferredFullChunksReachTheDatasetBeforeClose)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
    nbody::recorder<real> recorder;
    constexpr auto capacity = nbody::detail::chunk_type<real>::capacity(3, false);
    io::hdf5_writer<real> writer(this->path, {.flush_on_record = false});
    sim.record_steps(capacity, recorder, writer);
    EXPECT_EQ(writer.frame_count(), capacity + 1);
    File file(this->path.string());
    EXPECT_EQ(file.getDataSet("trajectory/time").getElementCount(), capacity);
    writer.close();
    io::hdf5_reader<real> reader(this->path);
    EXPECT_EQ(reader.frame_count(), capacity + 1);
    ASSERT_TRUE(reader.metadata());
    EXPECT_EQ(reader.metadata()->samples, capacity + 1);
}

TYPED_TEST(WriterTest, MetadataOnlyUpdatesFollowFlushPolicy)
{
    using real = TypeParam;
    for (bool immediate : {true, false})
    {
        nbody::simulation sim(this->system(), ode::ode_euler<real>(0.125));
        nbody::recorder<real> recorder({.save = nbody::every_steps(9), .initial = false, .final = false});
        io::hdf5_options options{.overwrite = true};
        if (!immediate)
        {
            options.flush_on_record = false;
        }
        io::hdf5_writer<real> writer(this->path, options);
        sim.record_steps(1, recorder, writer);
        EXPECT_EQ(File(this->path.string()).exist("statistics"), immediate);
        writer.flush();
        sim.record_steps(2, recorder, writer);
        {
            io::hdf5_reader<real> reader(this->path);
            ASSERT_TRUE(reader.metadata());
            EXPECT_EQ(reader.metadata()->counts.accepted, immediate ? 3u : 1u);
        }
        writer.close();
        io::hdf5_reader<real> reader(this->path);
        ASSERT_TRUE(reader.metadata());
        EXPECT_EQ(reader.metadata()->counts.accepted, 3u);
        EXPECT_EQ(reader.frame_count(), 0u);
    }
}

TYPED_TEST(WriterTest, UnavailableWriterStopsBeforeAnySolverWork)
{
    nbody::simulation sim(this->system(), ode::ode_euler<TypeParam>(0.25));
    nbody::recorder<TypeParam> recorder({.save = nbody::every_steps(5), .initial = false, .final = false});
    io::hdf5_writer<TypeParam> writer(this->path);
    ASSERT_TRUE(writer.is_open());
    sim.record_steps(1, recorder, writer);
    auto moved = std::move(writer);
    EXPECT_FALSE(writer.is_open());
    EXPECT_THROW(sim.record_steps(1, recorder, writer), std::logic_error);
    EXPECT_EQ(sim.time(), 0.25);

    ASSERT_TRUE(moved.is_open());
    sim.record_steps(1, recorder, moved);
    moved.close();
    EXPECT_FALSE(moved.is_open());
    EXPECT_THROW(sim.record(1, recorder, moved), std::logic_error);
    EXPECT_EQ(sim.time(), 0.5);
    EXPECT_EQ(sim.solver().get_nstep(), 2u);
    EXPECT_EQ(sim.solver().get_neval(), 2u);
    EXPECT_EQ(recorder.metadata()->counts.accepted, 2u);
    EXPECT_EQ(recorder.sample_count(), 0u);
}

TYPED_TEST(WriterTest, FailedDatasetCreationMarksWriterUnavailable)
{
    io::hdf5_writer<TypeParam> writer(this->path);
    /* Force a name collision during initialization without relying on disk limits. */
    File(this->path.string(), File::ReadWrite).createGroup("particles");
    HighFive::SilenceHDF5 quiet;
    EXPECT_THROW(writer.initialize(this->ids, false), HighFive::Exception);
    EXPECT_FALSE(writer.is_open());
    nbody::simulation sim(this->system(), ode::ode_euler<TypeParam>(0.25));
    nbody::recorder<TypeParam> recorder;
    EXPECT_THROW(sim.record_steps(1, recorder, writer), std::logic_error);
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(WriterTest, CompressedSegmentsPreserveSelectionAndMetadata)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_gr15<real>(0.25));
    auto reference = sim;
    nbody::recorder<real> recorder({.save = nbody::at_times({0, 0.125, 0.5, 0.875, 1}),
                                    .particles = {Id{2}, Id{0}},
                                    .save_velocities = true,
                                    .initial = false,
                                    .final = false,
                                    .units = {.length = "km", .mass = "kg", .time = "s"}});
    auto expected = reference.record(1, recorder);
    recorder.reset();
    io::hdf5_writer<real> writer(this->path, {.compression = 4});
    sim.record(0.5, recorder, writer);
    EXPECT_EQ(writer.frame_count(), 3u);
    sim.record(0.5, recorder, writer);
    writer.close();
    EXPECT_EQ(writer.frame_count(), expected.frame_count());

    File file(this->path.string());
    EXPECT_EQ(file.getDataSet("particles/id").read<std::vector<unsigned>>(), (std::vector<unsigned>{2, 0}));
    EXPECT_EQ(file.getDataSet("particles/name").read<std::vector<std::string>>(), (std::vector<std::string>{"C", "A"}));
    const auto times = file.getDataSet("trajectory/time").read<std::vector<real>>();
    EXPECT_EQ(times, recorder.save_times());
    EXPECT_EQ(file.getDataSet("recording/save_times").read<std::vector<real>>(), times);
    const auto pos = file.getDataSet("trajectory/position/y");
    const auto vel = file.getDataSet("trajectory/velocity/y");
    EXPECT_EQ(pos.getDataType().getSize(), sizeof(real));
    ASSERT_EQ(pos.getDimensions(), (std::vector<std::size_t>{5, 2}));
    for (std::size_t i = 0; i < times.size(); ++i)
    {
        const auto frame = expected.frame(i);
        std::array<real, 2> values;
        pos.select({i, 0}, {1, 2}).read_raw(values.data());
        const auto &[time, positions, velocities] = frame;
        EXPECT_TRUE(std::ranges::equal(values, positions.y));
        vel.select({i, 0}, {1, 2}).read_raw(values.data());
        EXPECT_TRUE(std::ranges::equal(values, velocities->y));
    }
    auto stats = file.getGroup("statistics");
    EXPECT_EQ(stats.getAttribute("samples").read<unsigned>(), 5u);
    EXPECT_EQ(stats.getAttribute("accepted").read<unsigned>(), sim.solver().get_nstep());
    EXPECT_EQ(stats.getAttribute("end_time").read<real>(), 1);
    EXPECT_EQ(file.getGroup("solver").getAttribute("controller").read<std::string>(), "PRS23");
    EXPECT_EQ(file.getGroup("units").getAttribute("length").read<std::string>(), "km");
}

TYPED_TEST(WriterTest, ExportsFullChunksAndPartialTail)
{
    using real = TypeParam;
    constexpr auto frames = nbody::detail::chunk_type<real>::capacity(2, false);
    static_assert(frames == 4096);
    static_assert(nbody::detail::chunk_type<real>::capacity(10000000, true) == 1);
    nbody::trajectory<real> history(this->ids);
    ode::state<real> state;
    state.resize(2);
    for (std::size_t i = 0; i < 2 * frames + 1; ++i)
    {
        state.pos.z[1] = i;
        history.append(i, state);
    }
    io::hdf5_writer<real> writer(this->path);
    writer.write(history);
    writer.close();
    File file(this->path.string());
    EXPECT_FALSE(file.exist("trajectory/velocity"));
    EXPECT_FALSE(file.exist("solver"));
    auto z = file.getDataSet("trajectory/position/z");
    ASSERT_EQ(z.getDimensions(), (std::vector<std::size_t>{2 * frames + 1, 2}));
    EXPECT_EQ(z.read<std::vector<std::vector<real>>>().back()[1], 2 * frames);
}

TYPED_TEST(WriterTest, MoveFlushCloseAndValidation)
{
    using real = TypeParam;
    io::hdf5_writer<real> writer(this->path);
    ode::state<real> state;
    state.resize(2);
    EXPECT_THROW(writer.append(0, state), std::logic_error);
    EXPECT_THROW(writer.initialize({}, false), std::invalid_argument);
    std::array<Id, 2> duplicate{Id{2}, Id{2}};
    EXPECT_THROW(writer.initialize(duplicate, false), std::invalid_argument);
    writer.initialize(this->ids, false);
    writer.append(0, state);
    auto moved = std::move(writer);
    EXPECT_EQ(writer.frame_count(), 0u);
    EXPECT_TRUE(writer.ids().empty());
    EXPECT_EQ(moved.frame_count(), 1u);
    EXPECT_THROW(moved.set_metadata({}), std::invalid_argument);
    EXPECT_EQ(File(this->path.string()).getDataSet("trajectory/time").getElementCount(), 0u);
    moved.flush();
    EXPECT_THROW(moved.append(0, state), std::invalid_argument);
    EXPECT_THROW(moved.append(1, {}), std::invalid_argument);
    moved.append(1, state);
    moved.close();
    moved.close();
    EXPECT_THROW(moved.append(2, state), std::logic_error);
    File file(this->path.string());
    EXPECT_EQ(file.getDataSet("trajectory/time").read<std::vector<real>>(), (std::vector<real>{0, 1}));
}

TYPED_TEST(WriterTest, FixedExportAndExplicitOverwrite)
{
    using real = TypeParam;
    using Writer = io::hdf5_writer<real>;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.25));
    nbody::recorder<real> recorder({.save = nbody::every(0.125)});
    const auto history = sim.record_steps(2, recorder);
    {
        Writer writer(this->path);
        writer.write(history);
    }
    HighFive::SilenceHDF5 quiet;
    EXPECT_THROW((void)Writer(this->path), HighFive::FileException);
    EXPECT_THROW((void)Writer(this->path, {.compression = 10, .overwrite = true}), std::invalid_argument);
    {
        File file(this->path.string());
        EXPECT_FALSE(file.getGroup("solver").hasAttribute("atol"));
        auto recording = file.getGroup("recording");
        EXPECT_EQ(recording.getAttribute("save_interval").read<real>(), 0.125);
        EXPECT_EQ(file.getDataSet("trajectory/time").getElementCount(), 5u);
    }
    Writer fresh(this->path, {.overwrite = true});
    fresh.initialize(this->ids, false);
    fresh.close();
    File file(this->path.string());
    EXPECT_EQ(file.getDataSet("trajectory/time").getElementCount(), 0u);
    EXPECT_FALSE(file.exist("statistics"));
}

/// Both HDF5 entry points end at the requested time. The streaming form can still select another policy.
TYPED_TEST(WriterTest, StreamedRecordingsEndAtTheRequestedTime)
{
    using real = TypeParam;
    using enum ode::endpoint_policy;
    const real target = 0.3;
    const auto last_time = [&](std::optional<ode::endpoint_policy> endpoint = {}) {
        nbody::simulation sim(this->system(), ode::ode_leapfrog<real>(0.125));
        io::record(this->path, sim, 0.3, {.endpoint = endpoint}, {.overwrite = true});
        const io::hdf5_reader<real> file(this->path);
        EXPECT_EQ(file.metadata()->end_time, sim.time());
        return file.frame(file.frame_count() - 1).time;
    };
    EXPECT_EQ(last_time(), target);
    EXPECT_EQ(last_time(exact), target);
    EXPECT_EQ(last_time(fixed_step_nearest), real{0.25});
    EXPECT_EQ(last_time(fixed_step_before), real{0.25});
    EXPECT_EQ(last_time(fixed_step_after), real{0.375});

    std::filesystem::remove(this->path);
    const nbody::method<ode::ode_leapfrog<real>> method(0.125);
    const auto history = io::hdf5(this->path).record(this->system(), method, 0.3);
    EXPECT_EQ(history.time(history.frame_count() - 1), target);
}

/// Streaming to a file uses the same velocity default as run() and record().
TYPED_TEST(WriterTest, StreamedRecordingsSaveVelocitiesByDefault)
{
    using real = TypeParam;
    const auto saves_velocities = [&](const nbody::run_options &options) {
        nbody::simulation sim(this->system(), ode::ode_leapfrog<real>(0.125));
        io::record(this->path, sim, 0.25, options, {.overwrite = true});
        return io::hdf5_reader<real>(this->path).metadata()->settings->velocities;
    };
    EXPECT_TRUE(saves_velocities({}));
    EXPECT_FALSE(saves_velocities({.save_velocities = false}));
}

/// Opening with overwrite truncates the file, so an invalid policy must be rejected first.
TYPED_TEST(WriterTest, InvalidEndpointKeepsTheExistingRecording)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_dopri54<real>(0.125));
    io::record(this->path, sim, 1, {}, {.overwrite = true});
    const auto frames = io::hdf5_reader<real>(this->path).frame_count();
    const nbody::run_options nearest{.endpoint = ode::endpoint_policy::fixed_step_nearest};
    EXPECT_THROW(io::record(this->path, sim, 1, nearest, {.overwrite = true}), std::invalid_argument);
    EXPECT_EQ(sim.time(), 1);
    EXPECT_EQ(io::hdf5_reader<real>(this->path).frame_count(), frames);
}

TYPED_TEST(WriterTest, NoSamplesStillWritesRunSettings)
{
    using real = TypeParam;
    nbody::simulation sim(this->system(), ode::ode_euler<real>(0.25));
    nbody::recorder<real> recorder({.save = nbody::every_steps(5), .initial = false, .final = false});
    io::hdf5_writer<real> writer(this->path);
    sim.record_steps(1, recorder, writer);
    writer.close();
    File file(this->path.string());
    auto stats = file.getGroup("statistics");
    EXPECT_EQ(stats.getAttribute("samples").read<unsigned>(), 0u);
    EXPECT_EQ(stats.getAttribute("accepted").read<unsigned>(), 1u);
    EXPECT_EQ(file.getDataSet("trajectory/time").getElementCount(), 0u);
    EXPECT_EQ(file.getGroup("recording").getAttribute("save_every").read<unsigned>(), 5u);
}

TYPED_TEST(WriterTest, DestructorDrainsManualSamples)
{
    using real = TypeParam;
    ode::state<real> state;
    state.resize(2);
    {
        io::hdf5_writer<real> writer(this->path);
        writer.initialize(this->ids, true);
        EXPECT_THROW(writer.append(std::numeric_limits<real>::infinity(), state), std::invalid_argument);
        state.vel.z[0] = 12;
        writer.append(1, state);
        state.vel.z[0] = 0;
    }
    File file(this->path.string());
    auto vel = file.getDataSet("trajectory/velocity/z");
    EXPECT_EQ(vel.read<std::vector<std::vector<real>>>()[0][0], 12);
}
} // namespace
