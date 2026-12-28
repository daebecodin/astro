#include "core/analysis/system/conservation.h"
#include "core/analysis/system/differences.h"
#include "core/ode/ode.h"
#include "math/vector/vec_arithmetic.h"

#include <gtest/gtest.h>
#include <limits>

namespace
{
using namespace astro;
template <typename real> class ConservationTest : public ::testing::Test
{
  protected:
    auto simulation()
    {
        particle::particle_batch<real> bodies(units::normalized());
        bodies.add({"A", 1, 0, {-1, 0, 0}, {2, -0.5, 0}});
        bodies.add({"B", 1, 0, {1, 0, 0}, {2, 0.5, 0}});
        return nbody::simulation(nbody::make_system(bodies), ode::ode_rk4<real>(0.015625));
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(ConservationTest, Scalars);

TYPED_TEST(ConservationTest, MovingBinaryMatchesReorderedHistory)
{
    using real = TypeParam;
    auto sim = this->simulation();
    const auto initial = analysis::measure(sim);
    EXPECT_EQ(initial.energy(), 3.75);
    EXPECT_EQ(initial.angular_momentum.z, 1);
    nbody::recorder<real> recorder({.particles = {{1}, {0}}, .save_velocities = true});
    const auto history = sim.record_steps(64, recorder);
    const auto current = analysis::measure(sim);
    const auto last = analysis::measure(history, 64);
    EXPECT_EQ(current.energy(), last.energy());
    EXPECT_NEAR(current.center.x, 2, 1e-5);
    const auto drift = analysis::conservation(initial, current);
    const auto series = analysis::conservation(history);
    ASSERT_EQ(series.size(), 65u);
    EXPECT_EQ(series.front().energy_error, 0);
    const auto &[last_time, last_error, relative, linear, angular, displacement] = series.back();
    EXPECT_EQ(last_time, sim.time());
    const auto &[time, energy_error, relative_energy_error, momentum_drift, angular_momentum_drift,
                 center_of_mass_drift] = drift;
    EXPECT_EQ(last_error, energy_error);
    ASSERT_TRUE(relative_energy_error);
    EXPECT_LT(*relative_energy_error, 1e-5);
    EXPECT_LT(angular_momentum_drift, 1e-5);
    EXPECT_LT(momentum_drift, 1e-5);
    EXPECT_LT(center_of_mass_drift, 1e-5);
}

TYPED_TEST(ConservationTest, ZeroBaselineStillReportsAbsoluteErrors)
{
    analysis::measurements<TypeParam> initial{};
    auto current = initial;
    auto &[epoch, kinetic, potential, momentum, angular_momentum, center, center_velocity] = current;
    kinetic = 3;
    momentum = {3, 4, 0};
    angular_momentum = {0, 0, -2};
    center = {0, 1, 0};
    const auto drift = analysis::conservation(initial, current);
    const auto &[time, energy_error, relative_energy_error, momentum_drift, angular_momentum_drift,
                 center_of_mass_drift] = drift;
    EXPECT_FALSE(relative_energy_error);
    EXPECT_EQ(energy_error, 3);
    EXPECT_EQ(momentum_drift, 5);
    EXPECT_EQ(angular_momentum_drift, 2);
    EXPECT_EQ(center_of_mass_drift, 1);
}

TYPED_TEST(ConservationTest, RelativeChangeKeepsTheSignOfTheChange)
{
    using real = TypeParam;
    /* A bound orbit has negative energy. Gaining energy is still a positive change. */
    EXPECT_EQ(analysis::relative_change(real{-3}, real{-4}), real{0.25});
    EXPECT_EQ(analysis::relative_change(real{-5}, real{-4}), real{-0.25});
    EXPECT_EQ(analysis::relative_change(real{5}, real{4}), real{0.25});
    EXPECT_EQ(analysis::relative_change(real{4}, real{4}), real{0});
    EXPECT_FALSE(analysis::relative_change(real{1}, real{0}));
    EXPECT_FALSE(analysis::relative_change(real{0}, -real{0}));
    static_assert(analysis::relative_change(real{-3}, real{-4}) == real{0.25});
}

TYPED_TEST(ConservationTest, RejectsMissingVelocitiesAndIncompleteSelections)
{
    auto sim = this->simulation();
    nbody::recorder<TypeParam> positions({.save_velocities = false});
    nbody::recorder<TypeParam> subset({.particles = {{0}}, .save_velocities = true});
    auto history = sim.record_steps(1, positions);
    EXPECT_THROW((void)analysis::conservation(history), std::invalid_argument);
    history = sim.record_steps(1, subset);
    EXPECT_THROW((void)analysis::measure(history, 0), std::invalid_argument);
}
TYPED_TEST(ConservationTest, RoundoffAndScaledVectorsMatchTheirFormulas)
{
    using real = TypeParam;
    constexpr real epsilon = std::numeric_limits<real>::epsilon();
    static_assert(numeric::roundoff<real>(8) == 8 * epsilon);
    EXPECT_EQ(numeric::relative_roundoff(real{-4}, real{2}, 8), 32 * epsilon);
    EXPECT_EQ(numeric::relative_roundoff(real{0}, real{0}, 8), real{0});
    EXPECT_TRUE(analysis::same_epoch(real{1}, 1 + 4 * epsilon));
    EXPECT_FALSE(analysis::same_epoch(real{1}, 1 + 16 * epsilon));

    constexpr vec3<real> start{1, 2, 3}, direction{4, -2, 0};
    static_assert(math::vec::add_scaled(start, direction, real{0.5}) == vec3<real>{3, 1, 3});
    static_assert(math::vec::weighted_sum(2, start, real{0.5}, direction) == vec3<real>{4, 3, 6});
}
} // namespace
