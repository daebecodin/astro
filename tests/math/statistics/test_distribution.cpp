#include "core/physics/distribution/quantity_distribution.h"

#include <array>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <span>
#include <vector>

namespace
{
using namespace astro;
using namespace math::stats;

template <typename real> class DistributionTest : public ::testing::Test
{
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(DistributionTest, Scalars);

TEST(PhysicalDistribution, MixedUnitsAndSamples)
{
    const double u = 0.25;
    const auto r = annulus_radius(kilometers(1), meters(4000), u);
    EXPECT_EQ(r.value(), math::stats::annulus_radius(1., 4., u));
    EXPECT_EQ(power_law_radius(meters(1000), kilometers(4), dimensionless<double>{u}).value(),
              math::stats::power_law_radius(1000., 4000., u));
    EXPECT_EQ(gaussian(kilometers(1), meters(500), -0.5), meters(750));
    const auto p = polar_to_cartesian(kilometers(2), azimuth_angle(u), meters(-500));
    EXPECT_NEAR(p.x.value(), 0, 1e-14);
    EXPECT_EQ(p.y.value(), 2);
    EXPECT_EQ(p.z.value(), -0.5);
    EXPECT_THROW((void)annulus_radius(kilometers(1), meters(500), u), std::invalid_argument);
    EXPECT_THROW((void)polar_to_cartesian(meters(-1), degrees(0)), std::invalid_argument);
}

TEST(PhysicalDistribution, EngineSequence)
{
    std::mt19937 engine{42};
    auto replay = engine;
    const auto p = sample_annulus_position(kilometers(1), meters(4000), meters(500), engine);
    EXPECT_EQ(value(p), math::stats::sample_annulus_position(1., 4., 0.5, replay));
    EXPECT_EQ(annulus_radius(kilometers(1), meters(4000), engine).value(), math::stats::annulus_radius(1., 4., replay));
    EXPECT_EQ(gaussian(meters(1), meters(2), engine).value(), math::stats::gaussian(1., 2., replay));
    EXPECT_EQ(engine, replay);
}

/** Replay the same draws through the deterministic overloads. */
TYPED_TEST(DistributionTest, EngineAndSampleAgree)
{
    using real = TypeParam;
    std::mt19937 engine{42};
    auto replay = engine;
    const real low = 1, high = 4;
    EXPECT_EQ(annulus_radius(low, high, engine), annulus_radius(low, high, uniform_sample<real>(replay)));
    EXPECT_EQ(azimuth<real>(engine), azimuth(uniform_sample<real>(replay)));
    EXPECT_EQ(power_law_radius(low, high, engine), power_law_radius(low, high, uniform_sample<real>(replay)));
    std::normal_distribution<real> normal;
    EXPECT_EQ(gaussian(low, high, engine), gaussian(low, high, normal(replay)));
    EXPECT_EQ(engine, replay);
}

TYPED_TEST(DistributionTest, QuantilesInterpolateBetweenSortedValues)
{
    using real = TypeParam;
    using values_type = std::span<const real>;
    const std::vector<real> odd{5, 1, 3, 2, 4}, even{4, 1, 3, 2}, single{7};
    const auto original = odd;

    EXPECT_EQ(quantile(values_type(odd), 0), 1);
    EXPECT_EQ(quantile(values_type(odd), 0.25), 2);
    EXPECT_EQ(quantile(values_type(odd), 1), 5);
    EXPECT_EQ(quantile(values_type(even), 0.25), real{1.75});
    EXPECT_EQ(quantile(values_type(even), 0.75), real{3.25});
    for (const auto &values : {odd, even, single})
    {
        EXPECT_EQ(quantile(values_type(values), 0.5), median(values_type(values)));
        /* The requested ranks need no particular order. */
        const std::array<real, 4> ranks{1, 0.25, 0, 0.6};
        const auto together = quantiles(values_type(values), ranks);
        for (std::size_t i = 0; i < ranks.size(); ++i)
        {
            EXPECT_EQ(together[i], quantile(values_type(values), ranks[i]));
        }
    }
    EXPECT_EQ(odd, original);
}

TEST(Distribution, InvalidParametersPreserveEngine)
{
    std::mt19937 engine{42};
    const auto initial = engine;
    EXPECT_THROW(annulus_radius(2., 1., engine), std::invalid_argument);
    EXPECT_THROW(power_law_radius(0., 1., engine), std::invalid_argument);
    EXPECT_THROW(gaussian(1., 0., engine), std::invalid_argument);
    EXPECT_EQ(engine, initial);
}

TEST(Distribution, QuartilesNameTheirRanks)
{
    const std::vector<double> values{5, 1, 3, 2, 4};
    const auto [low, middle, high] = quantiles(std::span<const double>(values), quartile<double>::ranks);
    EXPECT_EQ(low, 2);
    EXPECT_EQ(middle, median(std::span<const double>(values)));
    EXPECT_EQ(high, 4);
}

TEST(Distribution, QuantilesRejectInvalidInput)
{
    using values_type = std::span<const double>;
    constexpr auto nan = std::numeric_limits<double>::quiet_NaN();
    const std::vector<double> values{1, 2}, broken{1, nan};
    EXPECT_THROW((void)quantile(values_type{}, 0.5), std::invalid_argument);
    EXPECT_THROW((void)quantile(values_type(broken), 0.5), std::invalid_argument);
    for (const double p : {-0.1, 1.1, nan})
    {
        EXPECT_THROW((void)quantile(values_type(values), p), std::invalid_argument);
        EXPECT_THROW((void)quantiles(values_type(values), std::array{0., p}), std::invalid_argument);
    }
}
} // namespace
