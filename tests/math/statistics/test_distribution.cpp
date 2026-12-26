#include "core/physics/distribution/quantity_distribution.h"

#include <gtest/gtest.h>
#include <random>

namespace
{
    using namespace astro;
    using namespace math::stats;

    template<typename real>
    class DistributionTest : public ::testing::Test {};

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
        EXPECT_EQ(annulus_radius(kilometers(1), meters(4000), engine).value(),
                  math::stats::annulus_radius(1., 4., replay));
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
        EXPECT_EQ(annulus_radius(low, high, engine),
                  annulus_radius(low, high, uniform_sample<real>(replay)));
        EXPECT_EQ(azimuth<real>(engine), azimuth(uniform_sample<real>(replay)));
        EXPECT_EQ(power_law_radius(low, high, engine),
                  power_law_radius(low, high, uniform_sample<real>(replay)));
        std::normal_distribution<real> normal;
        EXPECT_EQ(gaussian(low, high, engine), gaussian(low, high, normal(replay)));
        EXPECT_EQ(engine, replay);
    }

    TYPED_TEST(DistributionTest, InvalidParametersPreserveEngine)
    {
        using real = TypeParam;
        std::mt19937 engine{42};
        const auto initial = engine;
        EXPECT_THROW(annulus_radius(real{2}, real{1}, engine), std::invalid_argument);
        EXPECT_THROW(power_law_radius(real{0}, real{1}, engine), std::invalid_argument);
        EXPECT_THROW(gaussian(real{1}, real{0}, engine), std::invalid_argument);
        EXPECT_EQ(engine, initial);
    }
}
