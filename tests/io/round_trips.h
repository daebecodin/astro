/** @file
 * Checks that every file format must pass. `file` is an object such as io::csv or io::fits.
 */
#pragma once

#include "astro.h"
#include "io.h"
#include "units/system/normalization.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <variant>
#include <vector>

namespace round_trips
{
using namespace astro;
using particle::particle_batch;
using particle::particle_id;

template <class R> void expect_same(const particle_batch<R> &a, const particle_batch<R> &b)
{
    EXPECT_TRUE(std::ranges::equal(a.ids(), b.ids()));
    EXPECT_TRUE(std::ranges::equal(a.names(), b.names()));
    EXPECT_TRUE(std::ranges::equal(a.masses(), b.masses()));
    EXPECT_TRUE(std::ranges::equal(a.radii(), b.radii()));
    EXPECT_TRUE(a.initial_state().pos == b.initial_state().pos);
    EXPECT_TRUE(a.initial_state().vel == b.initial_state().vel);
}

/** Numbers, names and gaps between the IDs must all survive a file, whatever the units. */
template <class R> particle_batch<R> demanding_batch(unit_system units)
{
    using limits = std::numeric_limits<R>;
    particle_batch<R> bodies(units);
    bodies.add({"A, B", limits::max(), limits::denorm_min(), {R(.1), -R(1) / 3, 0}, {limits::min(), 1, 2}});
    const auto erased = bodies.add({"erased", 1, 1, {}, {}});
    /* The only positive float that changes if its text is read as a double first. */
    constexpr float fragile = 7.038531e-26f;
    bodies.add({"say \"hi\"", R(fragile), R(1e-10), {limits::lowest(), 1, 1}, {R(6.674e-11), 1, 1}});
    bodies.add({"two\nlines", 0, 0, {1, 2, 3}, {4, 5, 6}});
    bodies.add({"", 1, 1, {limits::epsilon(), 1, 1}, {}});
    bodies.erase(erased);
    return bodies;
}

/** Units, and which files can name them. A file needs a symbol for each unit that it uses. */
struct unit_example
{
    unit_system units;
    bool named; /**< Mass, length and time have a symbol. */
};
const std::vector<unit_example> all_kinds_of_units{
    {units::si, true},
    {units::astronomical, true},
    {units::galactic, true},
    {units::custom(au(1), solar_masses(2), years(1)), false},
    {units::normalized(au(1), solar_masses(1)), false}, /* The time that fits has no symbol. */
    {units::normalized(au(2), solar_masses(3)), false},
    {units::normalized(units::values::G), false}, /* The numbers of SI, but without its units. */
};

/** Save and load particles in all kinds of units. */
template <class R> void check_particles(const auto &file)
{
    for (const auto &example : all_kinds_of_units)
    {
        const auto bodies = demanding_batch<R>(example.units);
        file.write(bodies, {.overwrite = true});
        expect_same(file.template load<R>(example.units).particles, bodies);
        if (example.named)
        {
            const auto copy = file.template load<R>().particles;
            EXPECT_EQ(copy.units(), example.units);
            expect_same(copy, bodies);
        }
        else
        {
            EXPECT_THROW((void)file.load(), std::invalid_argument);
        }
    }
}

/** All frames, times and step data must be the same, down to the last bit. */
template <class R> void expect_same_frames(const nbody::trajectory<R> &copy, const nbody::trajectory<R> &history)
{
    EXPECT_TRUE(std::ranges::equal(copy.ids(), history.ids()));
    ASSERT_EQ(copy.frame_count(), history.frame_count());
    ASSERT_EQ(copy.has_velocities(), history.has_velocities());
    for (std::size_t frame = 0; frame < copy.frame_count(); ++frame)
    {
        EXPECT_EQ(copy.time(frame), history.time(frame));
        for (const auto id : history.ids())
        {
            EXPECT_EQ(copy.position(frame, id), history.position(frame, id));
            if (history.has_velocities())
            {
                EXPECT_EQ(copy.velocity(frame, id), history.velocity(frame, id));
            }
        }
    }
}

template <class R> void expect_same_run(const nbody::trajectory<R> &copy, const nbody::trajectory<R> &history)
{
    expect_same_frames(copy, history);
    ASSERT_TRUE(copy.metadata());
    const auto &[settings, start, end, counts, samples, interrupted] = *history.metadata();
    EXPECT_EQ(*copy.metadata()->settings, *settings);
    EXPECT_EQ(copy.metadata()->start_time, start);
    EXPECT_EQ(copy.metadata()->end_time, end);
    EXPECT_EQ(copy.metadata()->counts, counts);
    EXPECT_EQ(copy.metadata()->interrupted, interrupted);
    const auto &[times, timesteps, evaluations, rejections] = history.diagnostics();
    EXPECT_EQ(copy.diagnostics().times, times);
    EXPECT_EQ(copy.diagnostics().timesteps, timesteps);
    EXPECT_EQ(copy.diagnostics().evaluations, evaluations);
    EXPECT_EQ(copy.diagnostics().rejections, rejections);
}

/** Save and read trajectories with all kinds of units and sampling. `after(example, history)` can check more. */
template <class R> void check_trajectories(const auto &file, const auto &after)
{
    const std::vector<particle_id> ids{{1}, {0}};
    const std::vector<nbody::run_options> choices{
        {.particles = ids, .diagnostics = {.save_every = 3}},
        {.save = every(.03), .initial = false, .diagnostics = {.save_every = 100}},
        {.save = at_times({.015, .07}), .save_velocities = false, .final = false},
        {.save = every_steps(4), .diagnostics = {.save_every = 2, .timesteps = false, .rejections = false}}};
    for (const auto &example : all_kinds_of_units)
    {
        particle_batch<R> bodies(example.units);
        bodies.add({"A, B", 1, 0, {R(.1), 0, 0}, {0, R(.3), 0}});
        bodies.add({"C", 1, R(1e-3), {-R(1) / 3, 0, 0}, {0, -R(.7), R(1e-7)}});
        bodies.add({"not always recorded", 0, 0, {5, 5, 5}, {}});
        const nbody::initial_conditions<R> start{
            bodies, .5, {.softening = R(.01), .gravity = nbody::gravity_solver::barnes_hut, .opening_angle = R(.3)}};
        for (const auto &sampling : choices)
        {
            auto sim = make_sim(start, nbody::method<ode::ode_dopri54<R>>({.dt = .01, .rtol = 1e-4}));
            auto options = sampling;
            if (auto *listed = std::get_if<at_times>(&options.save))
            {
                std::ranges::transform(listed->times, listed->times.begin(),
                                       [](const time_input &time) { return time_input(time.value + .5L); });
            }
            const auto history = sim.run(R(.1), options);
            file.write(history, {.overwrite = true});
            const auto copy = file.template read<R>();
            expect_same_run(copy, history);
            EXPECT_EQ(copy.has_physical_units(), example.units.has_physical_scale());
            after(example, history);
        }
    }
}

/**
 * A state keeps its epoch and gravity settings, and a restart continues with the same numbers.
 * Returns the trajectory that the file holds afterwards.
 */
inline nbody::trajectory<> check_restarts(const auto &file)
{
    const auto bodies = presets::binary({"A", solar_masses(1), au(.01)}, {"B", solar_masses(.5)},
                                        {.semi_major_axis = au(2)}, units::astronomical);
    const initial_conditions start{
        bodies, years(3), {.softening = au(.01), .gravity = nbody::gravity_solver::barnes_hut, .opening_angle = .25}};
    file.write(start);
    const auto copy = file.load();
    expect_same(copy.particles, bodies);
    EXPECT_EQ(copy.particles.units(), units::astronomical);
    auto sim = make_sim(copy, fixed::leapfrog(days(1)));
    EXPECT_EQ(sim.system().config(), make_sim(start, fixed::leapfrog(days(1))).system().config());
    EXPECT_EQ(sim.time(), 3);

    const auto history = sim.run(days(20));
    file.write(history, {.overwrite = true});
    const auto later = make_sim(file.load({.index = 7}), fixed::leapfrog(days(1)));
    EXPECT_EQ(later.time(), history.time(7));
    EXPECT_EQ(later.state().vel.at(1), history.velocity(7, particle_id{1}));
    EXPECT_NEAR(make_sim(file.load(units::si, {.index = 7}), fixed::leapfrog(days(1))).time() /
                    seconds(years(history.time(7))).value(),
                1, 1e-14);
    EXPECT_THROW((void)file.load({.index = 21}), std::out_of_range);
    return history;
}

/** The rules of run() are shared and tested with HDF5. This tests that a format takes part in them. */
void check_runs(const auto &file)
{
    const auto start = presets::binary({"A, B", solar_masses(1)}, {"C", solar_masses(.5)}, {.semi_major_axis = au(2)},
                                       units::astronomical);
    const auto sim = make_sim(start, adaptive::dopri54({.dt = days(1), .rtol = 1e-10}));
    const run_options sampling{.save = every(days(3)), .diagnostics = {.save_every = 4}};
    file.run(sim, {.duration = days(30), .sampling = sampling});
    EXPECT_EQ(sim.time(), 0);
    auto same = sim;
    const auto expected = same.run(days(30), sampling);
    expect_same_run(file.read(), expected);

    /* Another copy of the same run does nothing, and another run is refused. */
    file.run(sim, {.duration = days(30), .sampling = sampling});
    EXPECT_THROW(file.run(sim, {.duration = days(30)}), std::invalid_argument);
    expect_same_run(file.read(), expected);

    std::ostringstream from_file, from_memory;
    io::print(file, {.output = &from_file});
    io::print(file, {.index = 3, .format = {.output = &from_file}});
    io::print(expected, {.output = &from_memory});
    io::print(expected, 3, {.output = &from_memory});
    EXPECT_EQ(from_file.str(), from_memory.str());

    /* Not every format keeps the spaces around a name, so they do not make another run. */
    const auto named = [](const char *name) {
        return make_sim(presets::binary({name, .5}, {"B", .5}), fixed::rk4(.1));
    };
    file.run(named(" A \t "), {.duration = 1, .overwrite = true});
    EXPECT_NO_THROW(file.run(named(" A \t "), {.duration = 1}));
    EXPECT_NO_THROW(file.run(named("A"), {.duration = 1}));
    EXPECT_THROW(file.run(named("A A"), {.duration = 1}), std::invalid_argument);

    /* The same numbers can come from another number type, but the results of the runs differ. */
    const auto run = [&]<class R>(R step, bool overwrite) {
        particle_batch<R> bodies(units::normalized());
        bodies.add({"A", 1, 0, {1, 0, 0}, {0, .5, 0}});
        bodies.add({"B", 1, 0, {-1, 0, 0}, {0, -.5, 0}});
        file.run(make_sim(bodies, nbody::method<ode::ode_leapfrog<R>>(step)), {.duration = 1, .overwrite = overwrite});
    };
    run(.125f, true);
    EXPECT_NO_THROW(run(.125f, false));
    EXPECT_THROW(run(.125, false), std::invalid_argument);
}
} // namespace round_trips
