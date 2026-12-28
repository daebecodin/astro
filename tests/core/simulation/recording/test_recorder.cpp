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
    const auto &run = *data.metadata();
    ASSERT_TRUE(run.settings->adaptive);
    EXPECT_EQ(run.settings->adaptive->controller, "PRS23");
    EXPECT_EQ(run.counts.evaluations, reference.solver().get_neval());
    EXPECT_EQ(run.counts.accepted, reference.solver().get_nstep());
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

/* These rules do not depend on the number type, so each one is checked once. */
using RecorderRules = RecorderTest<double>;

/// Settings stay an aggregate, and each group borrows with the constness of its owner.
TEST_F(RecorderRules, SettingsGroupsBorrowTheirFields)
{
    using settings_type = nbody::run_settings<double>;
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

/// Changing any one field must make two otherwise identical run descriptions differ.
TEST_F(RecorderRules, RunDescriptionsCompareEveryField)
{
    using settings_type = nbody::run_settings<double>;
    using body_type = nbody::recorded_particle<double>;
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

/// Each part of a run description is checked and reports its own problem.
TEST_F(RecorderRules, InvalidRunDescriptionsNameTheProblem)
{
    using settings_type = nbody::run_settings<double>;
    auto sim = nbody::make_sim(system, nbody::method<ode::ode_dopri54<double>>(.1));
    const auto history = sim.run(.2);
    const settings_type valid = *history.metadata()->settings;
    const auto error_after = [&valid](auto change) {
        settings_type settings = valid;
        change(settings);
        return error_of([&] { nbody::detail::check_settings(settings); });
    };
    static constexpr auto infinity = std::numeric_limits<double>::infinity();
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
TEST_F(RecorderRules, DiagnosticsFillOnlySelectedColumns)
{
    for (const auto &[steps, evaluations, rejections] :
         {std::tuple{true, false, false}, {false, true, false}, {false, false, true}, {true, false, true}})
    {
        const nbody::diagnostic_options options{1, steps, evaluations, rejections};
        nbody::diagnostic_history<double> history;
        history.append(1, .5, {.accepted = 1, .rejected = 2, .evaluations = 3}, options);
        EXPECT_EQ(history.times, std::vector<double>{1});
        EXPECT_EQ(history.timesteps, std::vector<double>(steps, .5));
        EXPECT_EQ(history.evaluations, std::vector<std::size_t>(evaluations, 3));
        EXPECT_EQ(history.rejections, std::vector<std::size_t>(rejections, 2));

        auto uneven = options;
        uneven.timesteps = !steps;
        EXPECT_EQ(error_of([&] { nbody::detail::check_diagnostic_columns(history, uneven); }),
                  "Diagnostic columns differ from recording settings");
    }
}

TEST_F(RecorderRules, InitializesStorageOnceBeforeAnyFrames)
{
    struct Destination : Sink<double>
    {
        std::size_t starts{};
        void initialize(std::span<const Id> ids, bool velocities)
        {
            EXPECT_TRUE(times.empty());
            ASSERT_EQ(ids.size(), 2u);
            EXPECT_EQ(ids[0], Id{3});
            EXPECT_EQ(ids[1], Id{0});
            EXPECT_TRUE(velocities);
            ++starts;
        }
    };

    auto sim = fixed();
    nbody::recorder<double> recorder(
        {.particles = {Id{3}, Id{0}}, .save_velocities = true, .initial = false, .final = false});
    Destination sink;
    sim.record_steps(0, recorder, sink);
    EXPECT_EQ(sink.starts, 1u);
    sim.record_steps(2, recorder, sink);
    EXPECT_EQ(sink.starts, 1u);
    EXPECT_EQ(sink.times.size(), 2u);
}

TEST_F(RecorderRules, DisabledBoundariesAndBorrowedState)
{
    auto sim = fixed();
    nbody::recorder<double> recorder({.save = nbody::every_steps(2), .initial = false, .final = false});
    Sink<double> sink;
    sim.record_steps(1, recorder, sink);
    EXPECT_TRUE(sink.times.empty());
    sim.record(0.5, recorder, sink);
    EXPECT_EQ(sink.times, std::vector<double>{0.5});
    EXPECT_EQ(sink.source, &sim.state());
}

TEST_F(RecorderRules, ZeroStepsAndFreshTrajectories)
{
    auto sim = fixed();
    nbody::recorder<double> recorder;
    auto first = sim.record_steps(0, recorder);
    EXPECT_EQ(first.frame_count(), 1u);
    auto second = sim.record(0.1, recorder);
    EXPECT_EQ(second.frame_count(), 1u);
    EXPECT_EQ(sim.time(), 0);
    EXPECT_EQ(recorder.sample_count(), 1u);
}

TEST_F(RecorderRules, AdaptiveFinalRemainderCanBeBelowMinimum)
{
    ode::ode_gr15<double> solver(1);
    solver.set_dt_bounds(1, 2);
    nbody::simulation run(system, solver, 3);
    nbody::recorder<double> recorder;
    auto history = run.record(1.25, recorder);
    ASSERT_EQ(history.frame_count(), 3u);
    EXPECT_EQ(history.frame(1).time, 4);
    EXPECT_EQ(history.frame(2).time, 4.25);
    EXPECT_EQ(run.solver().get_dt(), 1);
}

TEST_F(RecorderRules, ManualSamplingRequiresInitializationAndValidTimes)
{
    auto sim = fixed();
    nbody::recorder<double> recorder;
    Sink<double> sink;
    EXPECT_THROW(recorder.sample(0, sim.state(), sink), std::logic_error);
    recorder.initialize(sim.system());
    const auto invalid = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(recorder.initial(invalid, sim.state(), sink), std::invalid_argument);
    EXPECT_THROW(recorder.sample(1, {}, sink), std::invalid_argument);
    EXPECT_EQ(recorder.sample_count(), 0u);
}

TEST_F(RecorderRules, MultipleTimeSamplesPerStepAndOrderedSelection)
{
    auto sim = fixed();
    sim.step();
    nbody::recorder<double> recorder(
        {.save = nbody::every(0.0625), .particles = {Id{3}, Id{0}}, .save_velocities = true});
    auto data = sim.record_steps(2, recorder);
    ASSERT_EQ(data.frame_count(), 9u);
    EXPECT_EQ(data.particle_count(), 2u);
    EXPECT_EQ(data.ids()[0], Id{3});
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

TEST_F(RecorderRules, MetadataFollowsSelectedColumnsAndOnlyCountsRecordedWork)
{
    auto sim = fixed();
    sim.step();
    nbody::recorder<double> recorder(
        {.save = nbody::every(0.125),
         .particles = {Id{3}, Id{0}},
         .units = {.length = "km", .mass = "kg", .time = "s"}});
    auto data = sim.record_steps(2, recorder);
    sim.step();
    sim.record_steps(1, recorder, data);
    recorder.reset();
    ASSERT_TRUE(data.metadata());
    const auto &run = *data.metadata();
    EXPECT_EQ(run.start_time, 0.25);
    EXPECT_EQ(run.end_time, 1.25);
    EXPECT_EQ(run.counts.accepted, 3u);
    EXPECT_EQ(run.counts.evaluations, 3u);
    EXPECT_EQ(run.samples, data.frame_count());
    const auto &settings = *run.settings;
    EXPECT_EQ(settings.system_size, 3u);
    EXPECT_EQ(settings.units.length, "km");
    EXPECT_EQ(settings.initial_dt, 0.25);
    EXPECT_EQ(settings.save_interval, 0.125);
    EXPECT_FALSE(settings.adaptive);
    ASSERT_EQ(settings.particles.size(), 2u);
    EXPECT_EQ(settings.particles[0].name, "D");
    EXPECT_EQ(settings.particles[1].id, Id{0});
}

TEST_F(RecorderRules, CopiesStartNewRunsAndMovesTransferRecording)
{
    auto original = fixed();
    nbody::recorder<double> recorder;
    auto data = original.record_steps(1, recorder);
    auto copy = original;
    EXPECT_THROW(copy.record_steps(1, recorder, data), std::invalid_argument);
    auto assigned = fixed();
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

TEST_F(RecorderRules, ExplicitTimesContinueAcrossCalls)
{
    auto sim = fixed();
    const std::vector<double> times{-1, 0, 0.0625, 0.125, 0.5, 0.875, 1};
    nbody::recorder<double> recorder(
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

/** Stored settings keep one field per choice, so files written before save_schedule stay readable. */
TEST_F(RecorderRules, EachScheduleFillsItsOwnSetting)
{
    const auto settings = [&](const nbody::save_schedule &save) {
        return *fixed().run(1, {.save = save}).metadata()->settings;
    };
    const auto steps = settings(nbody::every_steps(3));
    EXPECT_EQ(steps.save_every, 3u);
    EXPECT_FALSE(steps.save_interval);
    EXPECT_TRUE(steps.save_times.empty());

    const auto spacing = settings(nbody::every(0.5));
    EXPECT_EQ(spacing.save_every, 1u);
    EXPECT_EQ(spacing.save_interval, 0.5);
    EXPECT_TRUE(spacing.save_times.empty());

    const auto list = settings(nbody::at_times({0.25, 0.75}));
    EXPECT_EQ(list.save_every, 1u);
    EXPECT_FALSE(list.save_interval);
    EXPECT_EQ(list.save_times, (std::vector<double>{0.25, 0.75}));

    EXPECT_EQ(settings({}), settings(nbody::every_steps{}));
}

TEST_F(RecorderRules, DiagnosticCadenceContinuesAcrossRecordedSegments)
{
    auto sim = fixed();
    EXPECT_EQ(sim.solver().get_last_dt(), 0);
    sim.step();
    nbody::recorder<double> capture({.save = nbody::every_steps(5), .diagnostics = {.save_every = 2}});
    auto history = sim.record_steps(3, capture);
    sim.solve_steps(2);
    sim.record_steps(3, capture, history);

    const auto &data = history.diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = data;
    EXPECT_EQ(times, (std::vector<double>{0.75, 1.75, 2.25}));
    EXPECT_EQ(timesteps, (std::vector<double>{0.25, 0.25, 0.25}));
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

TEST_F(RecorderRules, DiagnosticSelectionIgnoresInterpolatedFrameTimes)
{
    auto sim = fixed();
    const auto history = sim.run(
        1, {.save = nbody::every(0.125), .diagnostics = {.save_every = 2, .timesteps = false, .rejections = false}});
    EXPECT_EQ(history.frame_count(), 9u);
    EXPECT_EQ(history.diagnostic_settings(),
              (nbody::diagnostic_options{.save_every = 2, .timesteps = false, .rejections = false}));
    const auto &data = history.diagnostics();
    const auto &[times, timesteps, evaluations, rejections] = data;
    EXPECT_EQ(times, (std::vector<double>{0.5, 1}));
    EXPECT_EQ(evaluations, (std::vector<std::size_t>{2, 4}));
    EXPECT_TRUE(timesteps.empty());
    EXPECT_TRUE(rejections.empty());
}

TEST_F(RecorderRules, StorageReceivesResolvedDiagnosticSettings)
{
    struct DiagnosticSink : Sink<double>
    {
        nbody::diagnostic_options received;

        void append_diagnostic(double, double, nbody::run_counts, const nbody::diagnostic_options &options)
        {
            received = options;
        }
    } sink;

    auto sim = fixed();
    nbody::recorder<double> capture({.diagnostics = {.save_every = 2, .evaluations = false}});
    sim.record_steps(2, capture, sink);
    EXPECT_EQ(sink.received.save_every, 2u);
    EXPECT_FALSE(sink.received.evaluations);
    EXPECT_EQ(sink.received, capture.metadata()->settings->diagnostics);
}

/** run(), run_steps() and a recorder share one set of options and one default. */
TEST_F(RecorderRules, EveryRecordingSavesVelocitiesUnlessAskedNotTo)
{
    auto sim = fixed();
    EXPECT_TRUE(sim.run(1).has_velocities());
    EXPECT_TRUE(sim.run_steps(1).has_velocities());
    nbody::recorder<double> capture;
    EXPECT_TRUE(sim.record(1, capture).has_velocities());

    const nbody::run_options positions{.save_velocities = false};
    EXPECT_FALSE(sim.run(1, positions).has_velocities());
    EXPECT_FALSE(sim.run_steps(1, positions).has_velocities());
    nbody::recorder<double> without(positions);
    EXPECT_FALSE(sim.record(1, without).has_velocities());
}

/// A second call continues the schedule of the first one, and no frame is saved twice where they meet.
TEST_F(RecorderRules, SchedulesContinueAcrossCalls)
{
    const auto times = [&](const nbody::save_schedule &save, bool velocities) {
        auto sim = fixed();
        nbody::recorder<double> recorder({.save = save, .save_velocities = velocities});
        auto data = sim.record(0.5, recorder);
        sim.record_steps(4, recorder, data);
        EXPECT_EQ(recorder.sample_count(), data.frame_count());
        EXPECT_EQ(data.has_velocities(), velocities);
        std::vector<double> result;
        for (std::size_t i = 0; i < data.frame_count(); ++i)
        {
            result.push_back(data.time(i));
        }
        return result;
    };
    EXPECT_EQ(times(nbody::every_steps(3), false), (std::vector<double>{0, 0.5, 0.75, 1.5}));
    EXPECT_EQ(times(nbody::every(0.375), true), (std::vector<double>{0, 0.375, 0.5, 0.75, 1.125, 1.5}));
}

TEST_F(RecorderRules, InvalidOptionsFailOnConstruction)
{
    using recorder_type = nbody::recorder<double>;
    constexpr auto nan = std::numeric_limits<double>::quiet_NaN();
    const auto rejects = [](const nbody::run_options &options) {
        EXPECT_THROW((void)recorder_type(options), std::invalid_argument);
    };
    rejects({.save = nbody::every_steps(0)});
    rejects({.save = nbody::every(nan)});
    rejects({.save = nbody::every(0)});
    rejects({.save = nbody::at_times({})});
    rejects({.save = nbody::at_times({nan})});
    rejects({.save = nbody::at_times({1, 1})});
    rejects({.save = nbody::at_times({2, 1})});
    rejects({.particles = {Id{2}, Id{2}}});
    rejects({.endpoint = ode::endpoint::exact});
}

/// Some options only fail once the simulation or the destination is known. Nothing may move before that.
TEST_F(RecorderRules, UnusableOptionsFailBeforeStepping)
{
    using recorder_type = nbody::recorder<double>;
    auto sim = fixed();
    sim.step();
    recorder_type unknown({.particles = {Id{1}}});
    EXPECT_THROW((void)sim.record(1, unknown), std::out_of_range);
    recorder_type tiny({.save = nbody::every(std::numeric_limits<double>::min())});
    EXPECT_THROW((void)sim.record_steps(1, tiny), std::range_error);
    /* Without a duration there is no end time, so a policy is an error and not ignored. */
    EXPECT_THROW((void)sim.run_steps(1, {.endpoint = ode::endpoint::exact}), std::invalid_argument);
    const nbody::diagnostic_options no_columns{1, false, false, false};
    EXPECT_THROW((void)sim.run_steps(1, {.diagnostics = no_columns}), std::invalid_argument);

    Sink<double> sink;
    recorder_type diagnostics({.diagnostics = {.save_every = 1}});
    EXPECT_THROW(sim.record_steps(1, diagnostics, sink), std::invalid_argument);
    EXPECT_TRUE(sink.times.empty());

    recorder_type positions({.save_velocities = false});
    const std::array ids{Id{3}, Id{2}, Id{0}};
    nbody::trajectory<double> wrong_order(ids);
    nbody::trajectory<double> wrong_fields(sim.system().particles().ids(), true);
    EXPECT_THROW(sim.record(1, positions, wrong_order), std::invalid_argument);
    EXPECT_THROW(sim.record(1, positions, wrong_fields), std::invalid_argument);
    EXPECT_THROW(sim.record(0, positions, wrong_order), std::invalid_argument);
    EXPECT_EQ(positions.sample_count(), 0u);
    EXPECT_EQ(sim.time(), 0.25);
}

/// The caller sees the write error, even if saving the run description fails as well.
TEST_F(RecorderRules, FailedWritesPublishNothing)
{
    struct BrokenSink : Sink<double>
    {
        void set_metadata(const nbody::run_metadata<double> &)
        {
            throw std::logic_error("Metadata unavailable");
        }
    };
    const auto check = [&](auto sink) {
        auto sim = fixed();
        nbody::recorder<double> recorder({.initial = false});
        sink.fail = true;
        EXPECT_THROW(sim.record_steps(1, recorder, sink), std::runtime_error);
        EXPECT_EQ(recorder.metadata()->counts.accepted, 1u);
        EXPECT_EQ(recorder.metadata()->samples, 0u);
        EXPECT_EQ(sim.time(), 0.25);
        sink.fail = false;
        recorder.final(sim.time(), sim.state(), sink);
        EXPECT_EQ(recorder.sample_count(), 1u);
    };
    check(Sink<double>{});
    check(BrokenSink{});
}

/// After a reset, a recorder must be reset too, even at the same time or before its first frame.
TEST_F(RecorderRules, ResetRequiresAFreshRecording)
{
    const auto check = [&](std::size_t steps, const nbody::run_options &options, const std::vector<double> &expected) {
        auto sim = fixed();
        nbody::recorder<double> recorder(options);
        auto history = sim.record_steps(steps, recorder);
        sim.reset();
        EXPECT_THROW(sim.record_steps(1, recorder, history), std::invalid_argument);
        EXPECT_EQ(sim.time(), 0);
        recorder.reset();
        EXPECT_EQ(recorder.sample_count(), 0u);
        Sink<double> sink;
        sim.record_steps(2, recorder, sink);
        EXPECT_EQ(sink.times, expected);
    };
    check(0, {}, {0, 0.25, 0.5});
    check(4, {.save = nbody::every_steps(3), .final = false}, {0});
    check(2, {.save = nbody::every(1.0), .initial = false, .final = false}, {});
}

/// Matching times and IDs are not enough: a recording continues only with its own run.
TEST_F(RecorderRules, RecordingsRejectOtherRuns)
{
    auto original = fixed();
    nbody::recorder<double> recorder;
    auto data = original.record_steps(1, recorder);
    const auto copy = std::make_shared<const nbody::system<double>>(original.system());
    for (const auto &source : {system, copy})
    {
        nbody::simulation other(source, ode::ode_euler<double>(0.25), 0.25);
        EXPECT_THROW(other.record_steps(1, recorder, data), std::invalid_argument);
        EXPECT_EQ(other.time(), 0.25);
        EXPECT_EQ(other.solver().get_nstep(), 0u);
        EXPECT_EQ(data.frame_count(), 2u);
    }
    original.record_steps(1, recorder, data);
    EXPECT_EQ(data.frame_count(), 3u);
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

/// A temporary cannot lend its fields, because the references would dangle.
template <class Settings>
concept lends_from_temporary = requires { Settings{}.solver(); };
static_assert(!lends_from_temporary<nbody::run_settings<double>>);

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

} // namespace
