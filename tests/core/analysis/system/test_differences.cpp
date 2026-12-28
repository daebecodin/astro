#include "core/analysis/system/differences.h"
#include "core/presets/presets.h"
#include "core/simulation/simulation.h"
#include "units/system/normalization.h"

#include <gtest/gtest.h>
#include <stdexcept>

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

TEST(Differences, RejectsRecordingsInDifferentUnits)
{
    const auto astronomical = recording(units::astronomical);
    const auto [position, velocity] = analysis::differences(astronomical, recording(units::astronomical));
    EXPECT_EQ(position, std::vector<double>(3));
    EXPECT_EQ(velocity, std::vector<double>(3));
    EXPECT_THROW((void)analysis::differences(astronomical, recording(units::si)), std::invalid_argument);
    EXPECT_THROW((void)analysis::differences(astronomical, unscaled_recording()), std::invalid_argument);
}
} // namespace
