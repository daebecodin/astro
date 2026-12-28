#include "core/analysis/system/differences.h"
#include "core/presets/presets.h"
#include "core/simulation/simulation.h"
#include "units/system/normalization.h"

#include <algorithm>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using namespace astro;

/** Two steps of the same circular binary, recorded with the given reference scales. */
auto recording(const unit_system &scales)
{
    const auto bodies = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)},
                                        {.semi_major_axis = au(2)}, scales);
    auto sim = nbody::make_sim(bodies, fixed::leapfrog(hours(1)));
    return sim.run(hours(2));
}

/** The same shape of recording, but in plain numbers without physical scales. */
auto unscaled_recording()
{
    auto sim = nbody::make_sim(presets::binary(), fixed::leapfrog(.01));
    return sim.run(.02);
}

TEST(SameUnits, ComparesTheReferenceScales)
{
    const auto astronomical = recording(units::astronomical);
    EXPECT_TRUE(analysis::same_units(astronomical, astronomical));
    EXPECT_TRUE(analysis::same_units(astronomical, recording(units::astronomical)));
    EXPECT_FALSE(analysis::same_units(astronomical, recording(units::si)));
}

/** Every normalized system labels its axes "L0", "M0" and "T0", whatever those stand for. */
TEST(SameUnits, EqualLabelsCanHideDifferentScales)
{
    const auto one_au = recording(units::normalized(au(1), solar_masses(1)));
    const auto two_au = recording(units::normalized(au(2), solar_masses(1)));
    ASSERT_EQ(one_au.metadata()->settings->units, two_au.metadata()->settings->units);
    EXPECT_FALSE(analysis::same_units(one_au, two_au));
}

TEST(SameUnits, RecordingsWithoutScalesMatchOnlyEachOther)
{
    const auto plain = unscaled_recording();
    const auto physical = recording(units::astronomical);
    ASSERT_FALSE(plain.has_physical_units());
    ASSERT_TRUE(physical.has_physical_units());
    EXPECT_TRUE(analysis::same_units(plain, unscaled_recording()));
    EXPECT_FALSE(analysis::same_units(plain, physical));
    EXPECT_FALSE(analysis::same_units(physical, plain));
}

/** Return why two recordings cannot be compared. Other units also change the times, which throws as well. */
std::string refusal(const auto &first, const auto &second)
{
    try
    {
        (void)analysis::differences(first, second);
    }
    catch (const std::invalid_argument &error)
    {
        return error.what();
    }
    return "none";
}

TEST(Differences, RejectsRecordingsInDifferentUnits)
{
    const auto astronomical = recording(units::astronomical);
    const auto [position, velocity] = analysis::differences(astronomical, recording(units::astronomical));
    EXPECT_EQ(position, std::vector<double>(3));
    EXPECT_EQ(velocity, std::vector<double>(3));

    /* A different length or time alone is enough, and so are plain numbers. */
    const auto in_kilometers = recording(units::custom(kilometers(1), solar_masses(1), years(1)));
    const auto in_days = recording(units::custom(au(1), solar_masses(1), days(1)));
    for (const auto &other : {in_kilometers, in_days, unscaled_recording()})
    {
        EXPECT_EQ(refusal(astronomical, other), "Reference units differ");
    }
}

/** Positions and velocities have no mass in their units, so the mass unit cannot make them differ. */
TEST(Differences, IgnoresTheMassUnit)
{
    const auto in_solar_masses = recording(units::astronomical);
    const auto in_kilograms = recording(units::custom(au(1), kilograms(1), years(1)));
    ASSERT_FALSE(analysis::same_units(in_solar_masses, in_kilograms));
    const auto [position, velocity] = analysis::differences(in_solar_masses, in_kilograms);
    constexpr double rounding = 1e-14;
    EXPECT_LT(std::ranges::max(position), rounding);
    EXPECT_LT(std::ranges::max(velocity), rounding);
}

/** One frame with three particles at rest, except for one z position and one y velocity. */
auto single_frame(std::size_t particle, double position, double velocity)
{
    const std::vector<particle::particle_id> ids{{0}, {1}, {2}};
    ode::state<double> state;
    state.resize(ids.size());
    auto &[positions, velocities] = state;
    positions.z[particle] = position;
    velocities.y[particle] = velocity;
    nbody::trajectory<double> history(ids, true);
    history.append(0, state);
    return history;
}

/** The later particles match exactly, which must not hide the broken one. */
TEST(Differences, NanInAnyParticleMakesTheFrameNan)
{
    constexpr double nan = std::numeric_limits<double>::quiet_NaN();
    const auto good = single_frame(0, 1, 1);
    for (const std::size_t particle : {0u, 1u, 2u})
    {
        const auto broken = single_frame(particle, nan, nan);
        for (const auto &[position, velocity] :
             {analysis::differences(broken, good), analysis::differences(good, broken)})
        {
            EXPECT_TRUE(std::isnan(position.at(0)));
            EXPECT_TRUE(std::isnan(velocity.at(0)));
        }
    }
}

TEST(Differences, ReportsTheLargestParticleError)
{
    const auto [position, velocity] = analysis::differences(single_frame(0, 1, -2), single_frame(1, 4, 5));
    EXPECT_EQ(position, std::vector<double>{4});
    EXPECT_EQ(velocity, std::vector<double>{5});
}
} // namespace
