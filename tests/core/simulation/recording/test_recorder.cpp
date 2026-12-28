#include "core/ode/ode.h"
#include "core/simulation/simulation.h"

#include <array>
#include <gtest/gtest.h>
#include <limits>
#include <utility>

namespace
{
using namespace astro;
using Id = particle::particle_id;

/** Return the error message of a call, or an empty string if it succeeds. */
std::string error_of(auto &&call)
{
    try
    {
        call();
    }
    catch (const std::invalid_argument &error)
    {
        return error.what();
    }
    return {};
}

/** An append-only consumer needs no dependency on trajectory storage. */
template <math::floating_point real> struct Sink
{
    std::vector<real> times;
    const ode::state<real> *source{};
    bool fail{};

    void append(real time, const ode::state<real> &state)
    {
        if (fail)
        {
            throw std::runtime_error("Write failed");
        }
        times.push_back(time);
        source = &state;
    }
};

static_assert(nbody::recording_storage<Sink<double>, double>);
static_assert(!nbody::recording_storage<Sink<double>, float>);

template <math::floating_point real> class RecorderTest : public ::testing::Test
{
  protected:
    std::shared_ptr<const nbody::system<real>> system;

    void SetUp() override
    {
        particle::particle_batch<real> bodies;
        bodies.add({"A", 0, 0, {1, 0, 0}, {0, 1, 0}});
        const auto removed = bodies.add({"B", 0, 0, {2, 0, 0}, {0, 2, 0}});
        bodies.add({"C", 0, 0, {3, 0, 0}, {0, 3, 0}});
        bodies.add({"D", 0, 0, {4, 0, 0}, {0, 4, 0}});
        bodies.erase(removed);
        system = nbody::make_system(bodies);
    }

    auto fixed() const
    {
        return nbody::simulation(system, ode::ode_euler<real>(0.25));
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(RecorderTest, Scalars);

template <class Settings>
concept grouped_settings = requires(Settings settings) {
    settings.solver();
    settings.source();
    settings.cadence();
    settings.contents();
};

/// Settings stay an aggregate, and each group borrows with the constness of its owner.
TYPED_TEST(RecorderTest, SettingsGroupsBorrowTheirFields)
{
    using settings_type = nbody::run_settings<TypeParam>;
    static_assert(std::is_aggregate_v<settings_type>);
    static_assert(grouped_settings<settings_type &> && grouped_settings<const settings_type &>);

    settings_type settings{
        .name = "Leapfrog", .method = "leapfrog", .initial_dt = 1, .system_size = 2, .save_every = 3};
    auto [name, method, dt, adaptive] = settings.solver();
    auto [every, interval, times] = settings.cadence();
    static_assert(std::same_as<decltype(name), std::string &>);
    static_assert(std::same_as<decltype(every), std::size_t &>);
    dt = 0.5;
    every = 4;
    EXPECT_EQ(settings.initial_dt, 0.5);
    EXPECT_EQ(settings.save_every, 4u);

    const auto &view = settings;
    const auto [gravity, units, references, size, particles] = view.source();
    const auto [velocities, initial, final] = view.contents();
    static_assert(std::same_as<decltype(size), const std::size_t &>);
    static_assert(std::same_as<decltype(final), const bool &>);
    EXPECT_EQ(&gravity, &settings.gravity);
    EXPECT_EQ(&units, &settings.units);
    EXPECT_EQ(&references, &settings.references);
    EXPECT_EQ(&size, &settings.system_size);
    EXPECT_EQ(&particles, &settings.particles);
    EXPECT_EQ(&velocities, &settings.velocities);
    EXPECT_EQ(&initial, &settings.initial);
    EXPECT_EQ(&final, &settings.final);
    EXPECT_EQ(&method, &settings.method);
    EXPECT_EQ(&adaptive, &settings.adaptive);
    EXPECT_EQ(&interval, &settings.save_interval);
    EXPECT_EQ(&times, &settings.save_times);
}

/// Counters add and subtract field by field, as when joining recorded segments.
TEST(RunCounts, CombineEveryCounter)
{
    constexpr nbody::run_counts before{3, 1, 12}, after{10, 4, 40};
    static_assert(after - before == nbody::run_counts{7, 3, 28});
    auto total = before;
    EXPECT_EQ(&(total += after - before), &total);
    EXPECT_EQ(total, after);
}

/// Changing any one field must make two otherwise identical run descriptions differ.
TYPED_TEST(RecorderTest, RunDescriptionsCompareEveryField)
{
    using settings_type = nbody::run_settings<TypeParam>;
    using body_type = nbody::recorded_particle<TypeParam>;
    const auto differs = [](const auto &reference, auto change) {
        auto other = reference;
        EXPECT_EQ(other, reference);
        change(other);
        return other != reference;
    };

    const body_type body{Id{4}, "A", 2, 1};
    EXPECT_TRUE(differs(body, [](auto &b) { b.id = Id{5}; }));
    EXPECT_TRUE(differs(body, [](auto &b) { b.name = "B"; }));
    EXPECT_TRUE(differs(body, [](auto &b) { b.mass = 3; }));
    EXPECT_TRUE(differs(body, [](auto &b) { b.radius = 0; }));

    const nbody::physical_scales scales{1, 2, 3, unit_system_mode::physical};
    EXPECT_TRUE(differs(scales, [](auto &s) { s.meters = 4; }));
    EXPECT_TRUE(differs(scales, [](auto &s) { s.gm = 4; }));
    EXPECT_TRUE(differs(scales, [](auto &s) { s.seconds = 4; }));
    EXPECT_TRUE(differs(scales, [](auto &s) { s.mode = unit_system_mode::normalized_physical; }));

    settings_type run{.name = "Leapfrog", .method = "leapfrog", .initial_dt = 1, .system_size = 1, .save_every = 1};
    run.particles = {body};
    EXPECT_TRUE(differs(run, [](auto &s) { s.name = "RK4"; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.method = "rk4"; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.initial_dt = 2; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.adaptive.emplace(); }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.gravity.softening = 1; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.units.length = "km"; }));
    EXPECT_TRUE(differs(run, [&](auto &s) { s.references = scales; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.system_size = 2; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.particles.front().mass = 3; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.save_every = 2; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.save_interval = 1; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.save_times = {1}; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.velocities = !s.velocities; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.initial = !s.initial; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.final = !s.final; }));
    EXPECT_TRUE(differs(run, [](auto &s) { s.diagnostics.save_every = 5; }));
}

/// A temporary cannot lend its fields, because the references would dangle.
template <class Settings>
concept lends_from_temporary = requires { Settings{}.solver(); };
static_assert(!lends_from_temporary<nbody::run_settings<double>>);

/// Each part of a run description is checked and reports its own problem.
TYPED_TEST(RecorderTest, InvalidRunDescriptionsNameTheProblem)
{
    using settings_type = nbody::run_settings<TypeParam>;
    auto sim = nbody::make_sim(this->system, nbody::method<ode::ode_dopri54<TypeParam>>(TypeParam(.1)));
    const auto history = sim.run(TypeParam(.2));
    const settings_type valid = *history.metadata()->settings;
    const auto error_after = [&valid](auto change) {
        settings_type settings = valid;
        change(settings);
        return error_of([&] { nbody::detail::check_settings(settings); });
    };
    static constexpr auto infinity = std::numeric_limits<TypeParam>::infinity();
    ASSERT_TRUE(valid.adaptive);
    EXPECT_EQ(error_after([](auto &) {}), "");
    EXPECT_EQ(error_after([](auto &s) { s.gravity.G = 0; }), "Invalid recorded system");
    EXPECT_EQ(error_after([](auto &s) { s.system_size = 0; }), "Invalid recorded system");
    EXPECT_EQ(error_after([](auto &s) { s.particles[0].mass = -1; }), "Invalid recorded particle");
    EXPECT_EQ(error_after([](auto &s) { s.save_every = 0; }), "Recording intervals must be positive and finite");
    EXPECT_EQ(error_after([](auto &s) { s.save_interval = infinity; }),
              "Recording intervals must be positive and finite");
    EXPECT_EQ(error_after([](auto &s) { s.save_every = 2, s.save_interval = 1; }), "Select one recording cadence");
    EXPECT_EQ(error_after([](auto &s) { s.save_times = {1}, s.save_interval = 1; }), "Select one recording cadence");
    EXPECT_EQ(error_after([](auto &s) { s.save_times = {2, 1}; }), "Trajectory times must be finite and increasing");
    EXPECT_EQ(error_after([](auto &s) { s.initial_dt = 0; }), "Timestep must be positive and finite");
    EXPECT_EQ(error_after([](auto &s) { s.adaptive->min_dt = s.initial_dt * 2; }),
              "Recorded timestep outside adaptive bounds");

    /* A saved starting state must not claim to have a solver. */
    const auto initial_state = [](auto &s) {
        s.method = nbody::initial_state_method;
        s.initial_dt = 0;
        s.adaptive.reset();
        s.velocities = s.initial = true;
    };
    EXPECT_EQ(error_after(initial_state), "");
    EXPECT_EQ(error_after([&](auto &s) { initial_state(s), s.initial_dt = 1; }), "Invalid initial state metadata");
    EXPECT_EQ(error_after([&](auto &s) { initial_state(s), s.velocities = false; }), "Invalid initial state metadata");
}

/// Only the selected diagnostic columns are filled, for every combination of columns.
TYPED_TEST(RecorderTest, DiagnosticsFillOnlySelectedColumns)
{
    for (const auto &[steps, evaluations, rejections] :
         {std::tuple{true, false, false}, {false, true, false}, {false, false, true}, {true, false, true}})
    {
        const nbody::diagnostic_options options{1, steps, evaluations, rejections};
        nbody::diagnostic_history<TypeParam> history;
        history.append(1, TypeParam(.5), {.accepted = 1, .rejected = 2, .evaluations = 3}, options);
        EXPECT_EQ(history.times, std::vector<TypeParam>{1});
        EXPECT_EQ(history.timesteps, std::vector<TypeParam>(steps, TypeParam(.5)));
        EXPECT_EQ(history.evaluations, std::vector<std::size_t>(evaluations, 3));
        EXPECT_EQ(history.rejections, std::vector<std::size_t>(rejections, 2));

        auto uneven = options;
        uneven.timesteps = !steps;
        EXPECT_EQ(error_of([&] { nbody::detail::check_diagnostic_columns(history, uneven); }),
                  "Diagnostic columns differ from recording settings");
    }
}

TYPED_TEST(RecorderTest, SelectedParticlesKeepRequestedOrderAndVelocities)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every_steps(2), .particles = {Id{3}, Id{0}}});
    auto data = sim.record_steps(3, recorder);
    ASSERT_EQ(data.frame_count(), 3u);
    EXPECT_EQ(data.frame(1).time, 0.5);
    const auto &[time, positions, velocities] = data.frame(2);
    EXPECT_EQ(time, 0.75);
    EXPECT_EQ(positions.y[0], 3);
    EXPECT_EQ(data.velocity(1, Id{0}).y, 1);
    EXPECT_EQ(data.ids()[0], Id{3});
    EXPECT_EQ(data.particle_count(), 2u);
}

TYPED_TEST(RecorderTest, ContinuationKeepsCadenceWithoutBoundaryDuplicates)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every_steps(3), .save_velocities = false});
    auto data = sim.record(0.5, recorder);
    sim.record_steps(4, recorder, data);
    const std::array expected{0., 0.5, 0.75, 1.5};
    ASSERT_EQ(data.frame_count(), expected.size());
    EXPECT_EQ(recorder.sample_count(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        EXPECT_EQ(data.frame(i).time, expected[i]);
    }
    EXPECT_FALSE(data.has_velocities());
}

TYPED_TEST(RecorderTest, InitializesStorageOnceBeforeAnyFrames)
{
    struct Destination : Sink<TypeParam>
    {
        std::size_t starts{};
        void initialize(std::span<const Id> ids, bool velocities)
        {
            EXPECT_TRUE(this->times.empty());
            ASSERT_EQ(ids.size(), 2u);
            EXPECT_EQ(ids[0], Id{3});
            EXPECT_EQ(ids[1], Id{0});
            EXPECT_TRUE(velocities);
            ++starts;
        }
    };

    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder(
        {.particles = {Id{3}, Id{0}}, .save_velocities = true, .initial = false, .final = false});
    Destination sink;
    sim.record_steps(0, recorder, sink);
    EXPECT_EQ(sink.starts, 1u);
    sim.record_steps(2, recorder, sink);
    EXPECT_EQ(sink.starts, 1u);
    EXPECT_EQ(sink.times.size(), 2u);
}

TYPED_TEST(RecorderTest, DisabledBoundariesAndBorrowedState)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every_steps(2), .initial = false, .final = false});
    Sink<TypeParam> sink;
    sim.record_steps(1, recorder, sink);
    const auto &[times, source, fail] = sink;
    EXPECT_TRUE(times.empty());
    sim.record(0.5, recorder, sink);
    EXPECT_EQ(times, std::vector<TypeParam>{0.5});
    EXPECT_EQ(source, &sim.state());
}

TYPED_TEST(RecorderTest, ZeroStepsAndFreshTrajectories)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder;
    auto first = sim.record_steps(0, recorder);
    EXPECT_EQ(first.frame_count(), 1u);
    auto second = sim.record(0.1, recorder);
    EXPECT_EQ(second.frame_count(), 1u);
    EXPECT_EQ(sim.time(), 0);
    EXPECT_EQ(recorder.sample_count(), 1u);
}

TYPED_TEST(RecorderTest, InvalidOptionsAndMissingIds)
{
    using recorder_type = nbody::recorder<TypeParam>;
    EXPECT_THROW((void)recorder_type({.save = nbody::every_steps(0)}), std::invalid_argument);
    EXPECT_THROW((void)recorder_type({.particles = {Id{2}, Id{2}}}), std::invalid_argument);
    auto sim = this->fixed();
    recorder_type recorder({.particles = {Id{1}}});
    EXPECT_THROW((void)sim.record(1, recorder), std::out_of_range);
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(RecorderTest, RejectsIncompatibleStorageBeforeStepping)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save_velocities = false});
    const std::array ids{Id{3}, Id{2}, Id{0}};
    nbody::trajectory<TypeParam> wrong_order(ids);
    nbody::trajectory<TypeParam> wrong_fields(sim.system().particles().ids(), true);
    EXPECT_THROW(sim.record(1, recorder, wrong_order), std::invalid_argument);
    EXPECT_THROW(sim.record(1, recorder, wrong_fields), std::invalid_argument);
    EXPECT_THROW(sim.record(0, recorder, wrong_order), std::invalid_argument);
    EXPECT_EQ(recorder.sample_count(), 0u);
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(RecorderTest, CleanupFailurePreservesOriginalException)
{
    struct BrokenSink : Sink<TypeParam>
    {
        void set_metadata(const nbody::run_metadata<TypeParam> &)
        {
            throw std::logic_error("Metadata unavailable");
        }
    };
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.initial = false});
    BrokenSink sink;
    sink.fail = true;
    EXPECT_THROW(sim.record_steps(1, recorder, sink), std::runtime_error);
    const auto &[settings, start, end, counts, samples, interrupted] = *recorder.metadata();
    EXPECT_EQ(counts.accepted, 1u);
    EXPECT_EQ(samples, 0u);
}

TYPED_TEST(RecorderTest, FailedWriteDoesNotPublishSample)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.initial = false});
    Sink<TypeParam> sink;
    sink.fail = true;
    EXPECT_THROW(sim.record_steps(1, recorder, sink), std::runtime_error);
    EXPECT_EQ(recorder.sample_count(), 0u);
    EXPECT_EQ(sim.time(), 0.25);
    sink.fail = false;
    recorder.final(sim.time(), sim.state(), sink);
    EXPECT_EQ(recorder.sample_count(), 1u);
}

TYPED_TEST(RecorderTest, ResetStartsIndependentSamplingSchedule)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every_steps(3), .final = false});
    auto first = sim.record_steps(4, recorder);
    sim.reset();
    EXPECT_THROW(sim.record_steps(1, recorder, first), std::invalid_argument);
    recorder.reset();
    EXPECT_EQ(recorder.sample_count(), 0u);
    Sink<TypeParam> sink;
    sim.record_steps(2, recorder, sink);
    EXPECT_EQ(sink.times, std::vector<TypeParam>{0});
}

TYPED_TEST(RecorderTest, AdaptiveFinalRemainderCanBeBelowMinimum)
{
    ode::ode_gr15<TypeParam> solver(1);
    solver.set_dt_bounds(1, 2);
    nbody::simulation run(this->system, solver, 3);
    nbody::recorder<TypeParam> recorder;
    auto history = run.record(1.25, recorder);
    ASSERT_EQ(history.frame_count(), 3u);
    EXPECT_EQ(history.frame(1).time, 4);
    EXPECT_EQ(history.frame(2).time, 4.25);
    EXPECT_EQ(run.solver().get_dt(), 1);
}

TYPED_TEST(RecorderTest, ManualSamplingRequiresInitializationAndValidTimes)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder;
    Sink<TypeParam> sink;
    EXPECT_THROW(recorder.sample(0, sim.state(), sink), std::logic_error);
    recorder.initialize(sim.system());
    const auto invalid = std::numeric_limits<TypeParam>::quiet_NaN();
    EXPECT_THROW(recorder.initial(invalid, sim.state(), sink), std::invalid_argument);
    EXPECT_THROW(recorder.sample(1, {}, sink), std::invalid_argument);
    EXPECT_EQ(recorder.sample_count(), 0u);
}

TYPED_TEST(RecorderTest, MultipleTimeSamplesPerStepAndOrderedSelection)
{
    auto sim = this->fixed();
    sim.step();
    nbody::recorder<TypeParam> recorder(
        {.save = nbody::every(0.0625), .particles = {Id{3}, Id{0}}, .save_velocities = true});
    auto data = sim.record_steps(2, recorder);
    ASSERT_EQ(data.frame_count(), 9u);
    for (std::size_t i = 0; i < data.frame_count(); ++i)
    {
        const auto frame = data.frame(i);
        const auto &[time, positions, velocities] = frame;
        EXPECT_EQ(time, 0.25 + i * 0.0625);
        EXPECT_EQ(positions.y[0], 4 * time);
        EXPECT_EQ(positions.y[1], time);
        EXPECT_EQ(velocities->y[0], 4);
    }
    EXPECT_EQ(sim.solver().get_nstep(), 3u);
}

TYPED_TEST(RecorderTest, GridPersistsAcrossOffGridFinalFrames)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every(0.375)});
    auto data = sim.record_steps(2, recorder);
    sim.record_steps(4, recorder, data);
    const std::array expected{0., 0.375, 0.5, 0.75, 1.125, 1.5};
    ASSERT_EQ(data.frame_count(), expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i)
    {
        EXPECT_EQ(data.frame(i).time, expected[i]);
    }
}

TYPED_TEST(RecorderTest, SparseGridDetectsResetEvenBeforeFirstWrite)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder({.save = nbody::every(1.0), .initial = false, .final = false});
    auto data = sim.record_steps(2, recorder);
    ASSERT_EQ(data.frame_count(), 0u);
    sim.reset();
    EXPECT_THROW(sim.record_steps(1, recorder, data), std::invalid_argument);
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(RecorderTest, InvalidOrUnrepresentableIntervalsFailBeforeStepping)
{
    using recorder_type = nbody::recorder<TypeParam>;
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW((void)recorder_type({.save = nbody::every(nan)}), std::invalid_argument);
    EXPECT_THROW((void)recorder_type({.save = nbody::every(0)}), std::invalid_argument);
    auto sim = this->fixed();
    sim.step();
    recorder_type tiny({.save = nbody::every(std::numeric_limits<TypeParam>::min())});
    EXPECT_THROW((void)sim.record_steps(1, tiny), std::range_error);
    EXPECT_EQ(sim.time(), 0.25);
}

TYPED_TEST(RecorderTest, MetadataFollowsSelectedColumnsAndOnlyCountsRecordedWork)
{
    auto sim = this->fixed();
    sim.step();
    nbody::recorder<TypeParam> recorder(
        {.save = nbody::every(0.125),
         .particles = {Id{3}, Id{0}},
         .units = {.length = "km", .mass = "kg", .time = "s"}});
    auto data = sim.record_steps(2, recorder);
    sim.step();
    sim.record_steps(1, recorder, data);
    recorder.reset();
    ASSERT_TRUE(data.metadata());
    const auto &run = *data.metadata();
    const auto &[settings, start, end, counts, samples, interrupted] = run;
    EXPECT_EQ(start, 0.25);
    EXPECT_EQ(end, 1.25);
    const auto &[accepted, rejected, evaluations] = counts;
    EXPECT_EQ(accepted, 3u);
    EXPECT_EQ(evaluations, 3u);
    EXPECT_EQ(samples, data.frame_count());
    const auto &[name, method, dt, adaptive, config, labels, refs, size, bodies, every, interval, schedule, velocities,
                 initial, final, diagnostics] = *settings;
    EXPECT_EQ(size, 3u);
    EXPECT_EQ(labels.length, "km");
    EXPECT_EQ(dt, 0.25);
    EXPECT_EQ(interval, 0.125);
    EXPECT_FALSE(adaptive);
    ASSERT_EQ(bodies.size(), 2u);
    EXPECT_EQ(bodies[0].name, "D");
    EXPECT_EQ(bodies[1].id, Id{0});
}

TYPED_TEST(RecorderTest, AdaptiveTimeGridPreservesAcceptedStepsAndCounters)
{
    nbody::simulation sim(this->system, ode::ode_gr15<TypeParam>(0.25), 2);
    auto reference = sim;
    nbody::recorder<TypeParam> recorder({.save = nbody::every(0.1)});
    auto data = sim.record(1, recorder);
    reference.solve(1);
    ASSERT_EQ(data.frame_count(), 11u);
    EXPECT_EQ(data.frame(10).time, sim.time());
    EXPECT_EQ(sim.solver().get_dt(), reference.solver().get_dt());
    EXPECT_EQ(sim.state().pos.y, reference.state().pos.y);
    const auto &[settings, start, end, counts, samples, interrupted] = *data.metadata();
    ASSERT_TRUE(settings->adaptive);
    EXPECT_EQ(settings->adaptive->controller, "PRS23");
    const auto &[accepted, rejected, evaluations] = counts;
    EXPECT_EQ(evaluations, reference.solver().get_neval());
    EXPECT_EQ(accepted, reference.solver().get_nstep());
}

TYPED_TEST(RecorderTest, IndependentRunsCannotContinueAtMatchingTime)
{
    auto original = this->fixed();
    nbody::recorder<TypeParam> recorder;
    auto data = original.record_steps(1, recorder);
    nbody::simulation other(this->system, ode::ode_euler<TypeParam>(0.25), 0.25);
    EXPECT_THROW(other.record(1, recorder, data), std::invalid_argument);
    EXPECT_EQ(other.time(), 0.25);
    EXPECT_EQ(other.solver().get_nstep(), 0u);
    EXPECT_EQ(data.frame_count(), 2u);
    original.record_steps(1, recorder, data);
    EXPECT_EQ(data.frame_count(), 3u);
}

TYPED_TEST(RecorderTest, CopiesStartNewRunsAndMovesTransferRecording)
{
    auto original = this->fixed();
    nbody::recorder<TypeParam> recorder;
    auto data = original.record_steps(1, recorder);
    auto copy = original;
    EXPECT_THROW(copy.record_steps(1, recorder, data), std::invalid_argument);
    auto assigned = this->fixed();
    assigned = original;
    EXPECT_THROW(assigned.record_steps(1, recorder, data), std::invalid_argument);

    auto moved = std::move(original);
    moved.record_steps(1, recorder, data);
    assigned = std::move(moved);
    assigned.record(0.25, recorder, data);
    EXPECT_EQ(assigned.time(), 0.75);
    EXPECT_EQ(data.frame_count(), 4u);
    EXPECT_EQ(data.metadata()->counts.accepted, 3u);
}

TYPED_TEST(RecorderTest, ResetAtSameTimeRequiresFreshRecording)
{
    auto sim = this->fixed();
    nbody::recorder<TypeParam> recorder;
    auto history = sim.record_steps(0, recorder);
    sim.reset();
    EXPECT_THROW(sim.record_steps(1, recorder, history), std::invalid_argument);
    EXPECT_EQ(sim.time(), 0);
    recorder.reset();
    Sink<TypeParam> sink;
    sim.record_steps(1, recorder, sink);
    EXPECT_EQ(sink.times, (std::vector<TypeParam>{0, 0.25}));
}

TYPED_TEST(RecorderTest, RefusesDifferentSystemWithMatchingIds)
{
    auto original = this->fixed();
    nbody::recorder<TypeParam> recorder;
    auto history = original.record_steps(1, recorder);
    auto other = std::make_shared<const nbody::system<TypeParam>>(original.system());
    nbody::simulation run(other, ode::ode_euler<TypeParam>(0.25), 1);
    EXPECT_THROW(run.record_steps(1, recorder, history), std::invalid_argument);
    EXPECT_EQ(run.time(), 1);
}

TYPED_TEST(RecorderTest, ExplicitTimesContinueAcrossCalls)
{
    auto sim = this->fixed();
    const std::vector<TypeParam> times{-1, 0, 0.0625, 0.125, 0.5, 0.875, 1};
    nbody::recorder<TypeParam> recorder(
        {.save = nbody::at_times({times.begin(), times.end()}),
         .particles = {Id{3}, Id{0}},
         .initial = false,
         .final = false});
    auto data = sim.record_steps(2, recorder);
    ASSERT_EQ(data.frame_count(), 4u);
    sim.record(0.75, recorder, data);
    ASSERT_EQ(data.frame_count(), 6u);
    EXPECT_EQ(data.metadata()->settings->save_times, times);
    for (std::size_t i = 0; i < data.frame_count(); ++i)
    {
        const auto frame = data.frame(i);
        const auto &[time, positions, velocities] = frame;
        EXPECT_EQ(time, times[i + 1]);
        EXPECT_EQ(positions.y[0], 4 * time);
        EXPECT_EQ(velocities->y[0], 4);
    }
    sim.reset();
    EXPECT_EQ(sim.record_steps(1, recorder).frame_count(), 3u);
}

TYPED_TEST(RecorderTest, ExplicitTimesSkipGapsAndKeepDistinctTargets)
{
    auto sim = this->fixed();
    const auto after = std::nextafter(TypeParam{0.5}, TypeParam{1});
    nbody::recorder<TypeParam> recorder({.save = nbody::at_times({0.25, 0.375, 0.5, after})});
    Sink<TypeParam> sink;
    sim.record_steps(1, recorder, sink);
    sim.step();
    sim.record_steps(1, recorder, sink);
    EXPECT_EQ(sink.times, (std::vector<TypeParam>{0, 0.25, 0.5, after, 0.75}));
}

TYPED_TEST(RecorderTest, RejectsInvalidTimes)
{
    using recorder_type = nbody::recorder<TypeParam>;
    const auto invalid = std::numeric_limits<TypeParam>::quiet_NaN();
    const auto rejects = [](const nbody::at_times &list) {
        EXPECT_THROW((void)recorder_type({.save = list}), std::invalid_argument);
    };
    rejects(nbody::at_times({}));
    rejects(nbody::at_times({invalid}));
    rejects(nbody::at_times({1, 1}));
    rejects(nbody::at_times({2, 1}));
}

/** Stored settings keep one field per choice, so files written before save_schedule stay readable. */
TYPED_TEST(RecorderTest, EachScheduleFillsItsOwnSetting)
{
    const auto settings = [&](const nbody::save_schedule &save) {
        return *this->fixed().run(1, {.save = save}).metadata()->settings;
    };
    const auto steps = settings(nbody::every_steps(3));
    EXPECT_EQ(steps.save_every, 3u);
    EXPECT_FALSE(steps.save_interval);
    EXPECT_TRUE(steps.save_times.empty());

    const auto spacing = settings(nbody::every(0.5));
    EXPECT_EQ(spacing.save_every, 1u);
    EXPECT_EQ(spacing.save_interval, TypeParam(0.5));
    EXPECT_TRUE(spacing.save_times.empty());

    const auto list = settings(nbody::at_times({0.25, 0.75}));
    EXPECT_EQ(list.save_every, 1u);
    EXPECT_FALSE(list.save_interval);
    EXPECT_EQ(list.save_times, (std::vector<TypeParam>{0.25, 0.75}));

    EXPECT_EQ(settings({}), settings(nbody::every_steps{}));
}

TEST(TimeSamplerTest, CubicMotionAndDerivativeInsideOneStep)
{
    ode::state<double> state;
    state.resize(1);
    nbody::detail::time_sampler<double> sampler(0.25);
    sampler.begin(0, state);
    auto &[pos, vel] = state;
    pos.z[0] = 1;
    vel.z[0] = 3;
    std::size_t samples = 0;
    sampler.sample(1, state, [&](double t, const auto &sample) {
        const auto &[position, velocity] = sample;
        EXPECT_EQ(position.z[0], t * t * t);
        EXPECT_EQ(velocity.z[0], 3 * t * t);
        ++samples;
    });
    EXPECT_EQ(samples, 4u);
}

TEST(TimeSamplerTest, BinaryOrbitSamplingKeepsAdaptiveSolution)
{
    particle::particle_batch<double> bodies(units::normalized());
    bodies.add({"A", 0.5, 0, {-0.5, 0, 0}, {0, -0.5, 0}});
    bodies.add({"B", 0.5, 0, {0.5, 0, 0}, {0, 0.5, 0}});
    auto system = nbody::make_system(bodies);
    ode::ode_rkf45<double> solver(1);
    solver.set_tolerances(1e-11, 1e-11);
    nbody::simulation simulation(system, solver);
    auto reference = simulation;
    auto irregular = simulation;
    nbody::recorder<double> recorder({.save = nbody::every(0.01), .save_velocities = true});
    auto data = simulation.record(1, recorder);
    reference.solve(1);
    nbody::recorder<double> requested(
        {.save = nbody::at_times({0.013, 0.64}), .initial = false, .final = false});
    auto samples = irregular.record(1, requested);
    ASSERT_EQ(samples.frame_count(), 2u);
    EXPECT_EQ(samples.frame(0).time, 0.013);
    EXPECT_NEAR(samples.frame(1).positions.x[1], 0.5 * std::cos(0.64), 2e-8);
    EXPECT_EQ(irregular.solver().get_neval(), reference.solver().get_neval());
    EXPECT_EQ(irregular.state().pos.x, reference.state().pos.x);
    EXPECT_GT(data.metadata()->counts.rejected, 0u);
    EXPECT_EQ(simulation.solver().get_neval(), reference.solver().get_neval());
    EXPECT_EQ(simulation.state().pos.x, reference.state().pos.x);
    ASSERT_EQ(data.frame_count(), 101u);
    for (std::size_t i = 0; i < data.frame_count(); ++i)
    {
        const auto frame = data.frame(i);
        const auto &[time, positions, velocities] = frame;
        EXPECT_NEAR(time, i * 0.01, 1e-15);
        EXPECT_NEAR(positions.x[1], 0.5 * std::cos(time), 2e-8);
        EXPECT_NEAR(velocities->x[1], -0.5 * std::sin(time), 2e-6);
    }
}

TYPED_TEST(RecorderTest, DiagnosticCadenceContinuesAcrossRecordedSegments)
{
    auto sim = this->fixed();
    EXPECT_EQ(sim.solver().get_last_dt(), 0);
    sim.step();
    nbody::recorder<TypeParam> capture({.save = nbody::every_steps(5), .diagnostics = {.save_every = 2}});
    auto history = sim.record_steps(3, capture);
    sim.solve_steps(2);
    sim.record_steps(3, capture, history);

    const auto &data = history.diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = data;
    EXPECT_EQ(times, (std::vector<TypeParam>{0.75, 1.75, 2.25}));
    EXPECT_EQ(timesteps, (std::vector<TypeParam>{0.25, 0.25, 0.25}));
    EXPECT_EQ(evaluations, (std::vector<std::size_t>{2, 4, 6}));
    EXPECT_EQ(rejections, (std::vector<std::size_t>{0, 0, 0}));
    EXPECT_EQ(history.metadata()->counts.evaluations, 6u);
    sim.reset();
    EXPECT_EQ(sim.solver().get_last_dt(), 0);
    const auto short_run = sim.record_steps(1, capture);
    EXPECT_TRUE(short_run.diagnostics().times.empty());
    EXPECT_EQ(short_run.diagnostic_settings(), nbody::diagnostic_options{.save_every = 2});
    const auto disabled = sim.run_steps(3);
    EXPECT_TRUE(disabled.diagnostics().times.empty());
    EXPECT_EQ(disabled.diagnostic_settings().save_every, 0u);
}

TYPED_TEST(RecorderTest, DiagnosticSelectionIgnoresInterpolatedFrameTimes)
{
    auto sim = this->fixed();
    const auto history = sim.run(
        1, {.save = nbody::every(0.125), .diagnostics = {.save_every = 2, .timesteps = false, .rejections = false}});
    EXPECT_EQ(history.frame_count(), 9u);
    EXPECT_EQ(history.diagnostic_settings(),
              (nbody::diagnostic_options{.save_every = 2, .timesteps = false, .rejections = false}));
    const auto &data = history.diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = data;
    EXPECT_EQ(times, (std::vector<TypeParam>{0.5, 1}));
    EXPECT_EQ(evaluations, (std::vector<std::size_t>{2, 4}));
    EXPECT_TRUE(timesteps.empty());
    EXPECT_TRUE(rejections.empty());
}

TYPED_TEST(RecorderTest, StorageReceivesResolvedDiagnosticSettings)
{
    struct DiagnosticSink : Sink<TypeParam>
    {
        nbody::diagnostic_options received;

        void append_diagnostic(TypeParam, TypeParam, nbody::run_counts, const nbody::diagnostic_options &options)
        {
            received = options;
        }
    } sink;

    auto sim = this->fixed();
    nbody::recorder<TypeParam> capture({.diagnostics = {.save_every = 2, .evaluations = false}});
    sim.record_steps(2, capture, sink);
    EXPECT_EQ(sink.received.save_every, 2u);
    EXPECT_FALSE(sink.received.evaluations);
    EXPECT_EQ(sink.received, capture.metadata()->settings->diagnostics);
}

/** run(), run_steps() and a recorder share one set of options and one default. */
TYPED_TEST(RecorderTest, EveryRecordingSavesVelocitiesUnlessAskedNotTo)
{
    auto sim = this->fixed();
    EXPECT_TRUE(sim.run(1).has_velocities());
    EXPECT_TRUE(sim.run_steps(1).has_velocities());
    nbody::recorder<TypeParam> capture;
    EXPECT_TRUE(sim.record(1, capture).has_velocities());

    const nbody::run_options positions{.save_velocities = false};
    EXPECT_FALSE(sim.run(1, positions).has_velocities());
    EXPECT_FALSE(sim.run_steps(1, positions).has_velocities());
    nbody::recorder<TypeParam> without(positions);
    EXPECT_FALSE(sim.record(1, without).has_velocities());
}

/** The same options give the same recording from run() and record(). */
TYPED_TEST(RecorderTest, RunAndRecordReadTheSameOptions)
{
    const nbody::run_options options{.save = nbody::every(0.5), .diagnostics = {.save_every = 2}};
    auto first = this->fixed();
    auto second = this->fixed();
    const auto run = first.run(1.1, options);
    nbody::recorder<TypeParam> capture(options);
    const auto recorded = second.record(1.1, capture, ode::endpoint::exact);
    ASSERT_EQ(run.frame_count(), recorded.frame_count());
    for (std::size_t i = 0; i < run.frame_count(); ++i)
    {
        EXPECT_EQ(run.time(i), recorded.time(i));
        EXPECT_EQ(run.frame(i).positions.at(0), recorded.frame(i).positions.at(0));
    }
    EXPECT_EQ(run.time(run.frame_count() - 1), TypeParam(1.1));
    EXPECT_EQ(run.metadata()->settings->diagnostics.save_every, 2u);
    EXPECT_EQ(*run.metadata()->settings, *recorded.metadata()->settings);
}

/** Without a duration there is no end time, so a policy is an error and not ignored. */
TYPED_TEST(RecorderTest, EndpointNeedsADuration)
{
    auto sim = this->fixed();
    const nbody::run_options options{.endpoint = ode::endpoint::exact};
    EXPECT_THROW((void)sim.run_steps(1, options), std::invalid_argument);
    EXPECT_THROW(nbody::recorder<TypeParam>{options}, std::invalid_argument);
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(RecorderTest, InvalidDiagnosticsFailBeforeIntegration)
{
    auto sim = this->fixed();
    EXPECT_THROW(
        (void)sim.run_steps(
            1, {.diagnostics = {.save_every = 1, .timesteps = false, .evaluations = false, .rejections = false}}),
        std::invalid_argument);
    Sink<TypeParam> sink;
    nbody::recorder<TypeParam> capture({.diagnostics = {.save_every = 1}});
    EXPECT_THROW(sim.record_steps(1, capture, sink), std::invalid_argument);
    EXPECT_TRUE(sink.times.empty());
    EXPECT_EQ(sim.time(), 0);
}

TYPED_TEST(RecorderTest, AdaptiveRetriesNeverProduceSamples)
{
    particle::particle_batch<TypeParam> bodies(units::normalized());
    bodies.add({"A", 0.5, 0, {-0.5, 0, 0}, {0, -0.5, 0}});
    bodies.add({"B", 0.5, 0, {0.5, 0, 0}, {0, 0.5, 0}});
    auto system = nbody::make_system(bodies);
    nbody::simulation sim(system, ode::ode_rkf45<TypeParam>(1));
    auto reference = sim;
    nbody::recorder<TypeParam> recorder({.diagnostics = {.save_every = 1}});
    auto data = sim.record(1, recorder);
    reference.solve(1);
    EXPECT_GT(sim.solver().get_nreject(), 0u);
    const auto &diagnostics = data.diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = diagnostics;
    ASSERT_EQ(times.size(), sim.solver().get_nstep());
    EXPECT_EQ(rejections.back(), sim.solver().get_nreject());
    EXPECT_EQ(evaluations.back(), sim.solver().get_neval());
    EXPECT_EQ(timesteps.back(), sim.solver().get_last_dt());
    for (std::size_t i = 0; i < times.size(); ++i)
    {
        EXPECT_EQ(times[i], data.frame(i + 1).time);
        const auto elapsed = times[i] - data.frame(i).time;
        EXPECT_NEAR(timesteps[i], elapsed, std::numeric_limits<TypeParam>::epsilon());
    }
    EXPECT_EQ(data.metadata()->counts.rejected, sim.solver().get_nreject());
    EXPECT_EQ(data.frame_count(), sim.solver().get_nstep() + 1);
    EXPECT_EQ(data.frame(data.frame_count() - 1).time, sim.time());
    EXPECT_EQ(sim.state().pos.x, reference.state().pos.x);
    EXPECT_EQ(sim.solver().get_neval(), reference.solver().get_neval());
}
} // namespace
