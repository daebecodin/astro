/** @file
 * Check benchmark timing, failure handling, run equivalence and numerical convergence.
 */
#include "astro.h"
#include "io.h"
#include <gtest/gtest.h>
#include <algorithm>
#include <format>
#include <optional>
#include <sstream>

namespace
{
using namespace astro;
using enum astro::integrator;

TEST(Reporting, PhysicalClockAndScopedObserver)
{
    particle_batch bodies(units::normalized(solar_masses(1), years(100'000)));
    bodies.add({"A", 1, 0, {}, {1, 0, 0}});
    auto sim = make_sim(bodies, fixed::leapfrog(years(100)));
    std::ostringstream out;
    EXPECT_THROW((void)sim.report(io::console{.format = {.output = nullptr}}).run(1.), std::invalid_argument);
    EXPECT_EQ(sim.time(), 0);
    const auto history =
        sim.report(io::console{.progress = false, .time = units::year, .format = {.output = &out}})
            .run(megayears(2), {.save = every(years(1'000))});
    EXPECT_EQ(history.frame_count(), 2001u);
    const auto text = out.str();
    EXPECT_TRUE(text.contains("2000000 yr")) << text;
    EXPECT_TRUE(text.contains("Simulation complete"));
    (void)sim.run(years(100));
    EXPECT_EQ(out.str(), text);

    std::ostringstream scientific;
    const io::format style{.precision = 2, .notation = io::notation::scientific, .output = &scientific};
    (void)sim.report(io::console{.progress = false, .time = units::year, .format = style}).run(years(100));
    EXPECT_TRUE(scientific.str().contains("Time step           1.00e+02 yr")) << scientific.str();
}

/// Existing custom observers accept only the run and its target.
struct target_reporter
{
    double *target;

    void begin(const auto &, auto end)
    {
        *target = end;
    }
    void update(auto)
    {
    }
    void end(const auto &)
    {
    }
};

/// Observers can opt in to the endpoint policy that the run resolved.
struct endpoint_reporter
{
    std::optional<ode::endpoint> *seen;

    void begin(const auto &, auto, std::optional<ode::endpoint> endpoint = {})
    {
        *seen = endpoint;
    }
    void update(auto)
    {
    }
    void end(const auto &)
    {
    }
};

TEST(Reporting, EstimatedStepsFollowTheEndpointPolicy)
{
    using enum ode::endpoint;
    const auto check = [](double dt, double span, std::optional<ode::endpoint> endpoint) {
        std::ostringstream out;
        auto sim = make_sim(presets::binary(), fixed::leapfrog(dt));
        (void)sim.report(io::console{.progress = false, .format = {.output = &out}}).run(span, {.endpoint = endpoint});
        const auto expected = std::format("Estimated steps     {}\n", sim.solver().get_nstep());
        EXPECT_TRUE(out.str().contains(expected)) << "dt " << dt << " to " << span << ": " << expected << out.str();
    };
    for (const double span : {.1, .3, .6, .625, .7, .75})
    {
        for (const auto policy : {exact, fixed_step_nearest, fixed_step_before, fixed_step_after})
        {
            check(.25, span, policy);
        }
        check(.25, span, {});
    }
    /* Roundoff in the quotient must not add a step, and an oversized step still counts. */
    check(.01, 3, exact);
    check(.01, 7, exact);
    check(.1, 1, exact);
    check(1e14, 1, exact);
}

TEST(Reporting, CustomObserversMayIgnoreTheEndpoint)
{
    using enum ode::endpoint;
    auto sim = make_sim(presets::binary(), fixed::leapfrog(.25));
    double target{};
    (void)sim.report(target_reporter{&target}).run(1.);
    EXPECT_EQ(target, 1);

    std::optional<ode::endpoint> seen;
    (void)sim.report(endpoint_reporter{&seen}).run(1.);
    EXPECT_EQ(seen, exact);
    (void)sim.report(endpoint_reporter{&seen}).run(1., {.endpoint = fixed_step_after});
    EXPECT_EQ(seen, fixed_step_after);
    auto adaptive = make_sim(presets::binary(), adaptive::dopri54(.01));
    (void)adaptive.report(endpoint_reporter{&seen}).run(1.);
    EXPECT_EQ(seen, exact);
}

TEST(Bench, CompileTimeSweep)
{
    constexpr astro::methods methods{integrators{leapfrog, rk4, dopri54}, steps{.03, .05},
                                     tolerances{1e-6, tolerance{1e-9, 1e-12}}};
    auto binary = presets::binary();
    bench benchmark(binary, methods, {.trials = 2, .warmup = 1, .save_every = 3, .save_interval = .02});
    EXPECT_EQ(binary.size(), 2u);
    benchmark.reference<fixed::rk4>(.001);
    const auto results = benchmark.run(.1);
    ASSERT_EQ(results.size(), 8u);
    std::ostringstream out;
    io::print(results, {.output = &out});
    EXPECT_TRUE(out.str().contains("Median (s)"));
    for (const auto &row : results)
    {
        ASSERT_TRUE(row.reference);
        ASSERT_EQ(row.position_error.size(), 6u);
        EXPECT_EQ(row.position_error.front(), 0);
        EXPECT_EQ(row.velocity_error.front(), 0);
        ASSERT_TRUE(row.complete()) << row.method << " " << row.failure;
        EXPECT_EQ(row.trials.size(), 2u);
        EXPECT_GE(row.runtime(), 0);
        EXPECT_GE(row.iqr(), 0);
        EXPECT_EQ(row.elapsed.front(), 0);
        EXPECT_TRUE(std::ranges::is_sorted(row.elapsed));
        EXPECT_EQ(row.trace->frame_count(), row.elapsed.size());
        EXPECT_NEAR(row.trace->time(row.elapsed.size() - 1), .1, 1e-15);
        EXPECT_EQ(row.sampled->frame_count(), 6u);
        EXPECT_TRUE(row.peak.has_value());
    }
}

/// Independent solvers must finish on one shared epoch before their states can be compared.
TEST(Bench, ReferenceMatchesEverySolverEndpoint)
{
    constexpr methods sweep{integrators{leapfrog, rk4, dopri54}, steps{.01}, tolerances{1e-8}};
    for (const double span : {3., 7.})
    {
        bench compare(presets::binary(), sweep, {.trials = 1, .warmup = 0, .save_interval = .1});
        compare.reference<adaptive::gr15>(.01);
        for (const auto &row : compare.run(span))
        {
            ASSERT_TRUE(row.complete()) << row.name() << " to " << span << ": " << row.failure;
            const auto &path = row.history();
            EXPECT_EQ(path.time(path.frame_count() - 1), span) << row.name();
        }
    }
}

TEST(Bench, AllMethodsAndBuilder)
{
    auto binary = presets::binary();
    auto initial = make_system(binary);
    constexpr methods all{integrators{euler, euler_cromer, leapfrog, rk4, adams_bashforth, whfast, rkf45, dopri54,
                                      rkf78, vern65, vern98, gr15},
                          steps{.01}};
    const auto runs = bench(initial, all, {.trials = 1, .warmup = 0}).run(.1);
    ASSERT_EQ(runs.size(), 12u);
    for (const auto &row : runs)
    {
        EXPECT_TRUE(row.complete()) << row.name();
    }
    bench compare(initial, {.trials = 1});
    compare.against<fixed::rk4>(.01).against<adaptive::dopri54>(steps{.01}, tolerances{1e-7});
    EXPECT_EQ(compare.run(.1).size(), 2u);
    EXPECT_THROW((void)steps{0.}, std::invalid_argument);
    EXPECT_THROW((void)tolerances{-1.}, std::invalid_argument);
}

/** One timed run without a warmup. GCC 16 crashes when this is declared inside the template below. */
constexpr bench_options once{.trials = 1, .warmup = 0};

/// A method sweep and explicit against() calls must register the same rows in the same order.
template <math::floating_point R, std::size_t T> void expect_matching_rows(const tolerances<T> &errors)
{
    particle::particle_batch<R> bodies(units::normalized());
    bodies.add({"A", R{0.5}, 0, {R{0.5}, 0, 0}, {0, R{0.5}, 0}});
    bodies.add({"B", R{0.5}, 0, {R{-0.5}, 0, 0}, {0, R{-0.5}, 0}});
    const auto initial = make_system(bodies);
    constexpr steps sizes{.02, .01};
    constexpr integrators solvers{rk4, rkf45, dopri54, rkf78, vern65, vern98, gr15};

    using A = ode::adaptive<R>;
    bench<R> chained(initial, once);
    /* A sweep drops the tolerances for a fixed method, so rk4 is registered without them here. */
    chained.template against<typename ode::fixed<R>::rk4>(sizes)
        .template against<typename A::rkf45>(sizes, errors)
        .template against<typename A::dopri54>(sizes, errors)
        .template against<typename A::rkf78>(sizes, errors)
        .template against<typename A::vern65>(sizes, errors)
        .template against<typename A::vern98>(sizes, errors)
        .template against<typename A::gr15>(sizes, errors);
    const auto expected = chained.run(.04);
    const auto rows = bench<R>(initial, methods{solvers, sizes, errors}, once).run(.04);

    /* Two steps for rk4, then two steps with every tolerance for each of the six adaptive methods. */
    ASSERT_EQ(rows.size(), 2 + 12 * std::max(T, 1uz));
    ASSERT_EQ(rows.size(), expected.size());
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
        const auto &[method, step, error, failure] = rows[i].settings();
        const auto &[expected_method, expected_step, expected_error, expected_failure] = expected[i].settings();
        EXPECT_EQ(method, expected_method) << i;
        EXPECT_EQ(step, expected_step) << i;
        EXPECT_EQ(failure, "") << i;
        EXPECT_EQ(expected_failure, "") << i;
        ASSERT_EQ(error.has_value(), expected_error.has_value()) << i;
        if (error)
        {
            EXPECT_EQ(error->rtol, expected_error->rtol) << i;
            EXPECT_EQ(error->atol, expected_error->atol) << i;
        }
    }
}

TEST(Bench, SweepsAndAgainstRegisterTheSameRows)
{
    constexpr tolerances<0> defaults{};
    constexpr tolerances chosen{1e-3, tolerance{.rtol = 1e-4, .atol = 1e-5}};
    expect_matching_rows<float>(defaults);
    expect_matching_rows<float>(chosen);
    expect_matching_rows<double>(defaults);
    expect_matching_rows<double>(chosen);
}

/// Leaving out the tolerances registers one row per step with the solver's defaults.
TEST(Bench, AgainstStepsWithoutTolerances)
{
    bench compare(presets::binary(), {.trials = 1, .warmup = 0});
    compare.against<fixed::rk4>(steps{.02, .01}).against<adaptive::dopri54>(steps{.02, .01});
    const auto rows = compare.run(.1);
    ASSERT_EQ(rows.size(), 4u);
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
        const auto &row = rows[i];
        EXPECT_EQ(row.step, i % 2 == 0 ? .02 : .01) << i;
        EXPECT_FALSE(row.requested.has_value()) << i;
        EXPECT_TRUE(rows[i].complete()) << row.failure;
    }
}

TEST(Bench, FixedSolverRejectsExplicitTolerances)
{
    bench compare(presets::binary(), {.trials = 1, .warmup = 0});
    EXPECT_THROW(compare.against<fixed::rk4>(steps{.01}, tolerances{1e-6}), std::invalid_argument);
    /* The rejected call registers nothing. */
    EXPECT_THROW((void)compare.run(.1), std::invalid_argument);
}
} // namespace

TEST(Bench, FailedMethodAndZeroEnergy)
{
    using namespace astro;
    particle_batch bodies(units::normalized());
    bodies.add({"Tracer", 0, 0, {1, 0, 0}, {0, 1, 0}});
    bodies.add({"Star", 1});
    bench compare(make_system(bodies), {.trials = 1, .warmup = 0});
    compare.against<fixed::whfast>(.01).against<fixed::rk4>(.01);
    auto rows = compare.run(.1);
    ASSERT_EQ(rows.size(), 2u);
    EXPECT_FALSE(rows[0].complete());
    EXPECT_THROW((void)rows[0].runtime(), std::domain_error);
    EXPECT_TRUE(rows[1].complete());
    EXPECT_FALSE(rows[1].energy_error());
}

TEST(Run, MatchesExplicitPhysicalRecording)
{
    using namespace astro;
    auto binary = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)}, {.semi_major_axis = au(2)},
                                  units::astronomical);
    const auto source = make_system(binary);
    auto sim = make_sim<fixed::leapfrog>(source, hours(6), days(1));
    const auto run = sim.run(days(2), {.save = every(hours(12)), .diagnostics = {.save_every = 2}});
    EXPECT_TRUE(run.has_velocities());
    sim.reset();
    recorder capture({.save = every(hours(12)), .diagnostics = {.save_every = 2}});
    const auto baseline = sim.record(days(2), capture, endpoint::exact);
    ASSERT_EQ(run.frame_count(), baseline.frame_count());
    const auto &[times, energies] = analysis::total_energy(run);
    const auto &[expected_times, expected_energies] = analysis::total_energy(baseline);
    EXPECT_EQ(times, expected_times);
    EXPECT_EQ(energies, expected_energies);
    EXPECT_EQ(sim.solver().get_nstep(), 8u);
}

namespace
{
/** The normalized binary rotates at one radian per time unit about its barycenter. */
double binary_error(const astro::bench_result<double> &row)
{
    const auto &path = row.history();
    const auto last = path.frame_count() - 1;
    const double t = path.time(last);
    double error{};
    for (const auto id : path.ids())
    {
        const auto start = path.position(0, id);
        const auto [x, y, z] = path.position(last, id);
        const auto [vx, vy, vz] = path.velocity(last, id);
        const double exact_x = start.x * std::cos(t), exact_y = start.x * std::sin(t);
        error = std::max({error, std::hypot(x - exact_x, y - exact_y, z), std::hypot(vx + exact_y, vy - exact_x, vz)});
    }
    return error;
}

TEST(Bench, CircularBinaryConvergence)
{
    auto binary = presets::binary();
    constexpr methods convergence{integrators{leapfrog, rk4}, steps{.0625, .03125, .015625}};
    bench compare(make_system(binary), convergence, {.trials = 1, .warmup = 0});
    const auto results = compare.run(1.);
    ASSERT_EQ(results.size(), 6u);
    for (std::size_t i = 0; i < results.size(); ++i)
    {
        const auto &row = results[i];
        ASSERT_TRUE(row.complete());
        const auto &path = row.history();
        ASSERT_EQ(path.time(path.frame_count() - 1), 1.);
        const double error = binary_error(row);
        const double order = i < 3 ? 2 : 4;
        EXPECT_LT(error, i < 3 ? .001 : 1e-6);
        if (i % 3)
        {
            EXPECT_NEAR(std::log2(binary_error(results[i - 1]) / error), order, .15);
        }
    }
}
} // namespace
