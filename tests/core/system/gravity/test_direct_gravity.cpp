/* Check direct summation, storage reuse and invalid inputs. */
#include "core/system/gravity/direct_gravity.h"
#include "math/vector/vec_arithmetic.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <gtest/gtest.h>
#include <limits>
#include <random>
#include <span>
#include <stdexcept>
#include <vector>

namespace
{
using namespace astro;
template <typename real> class DirectGravityTest : public ::testing::Test
{
  protected:
    vec3_soa<real> pos, acc;
    std::vector<real> masses{2, 3};

    void SetUp() override
    {
        pos.resize(2);
        pos.set(1, {2, 0, 0});
        acc.resize(2);
        acc.set(0, {7, 8, 9});
    }

    void evaluate(real softening = 0)
    {
        nbody::direct_acceleration(pos, std::span<const real>{masses}, acc, 2, softening);
    }

    void resize_fields(std::size_t n)
    {
        pos.resize(n);
        acc.resize(n);
        masses.resize(n);
        if (n == 1)
        {
            acc.set(0, {1, 2, 3});
        }
    }

    void expect_balanced_pair()
    {
        const auto &[ax, ay, az] = acc;
        EXPECT_EQ(ax[0], 1.5);
        EXPECT_EQ(ax[1], -1);
        EXPECT_EQ(masses[0] * ax[0] + masses[1] * ax[1], 0);
        EXPECT_EQ(ay[0], 0);
        EXPECT_EQ(az[0], 0);
    }

    void prepare_triple()
    {
        pos.set(0, {1, -2, 3});
        pos.push_back({-1, 4, 2});
        masses.push_back(5);
        acc.resize(3);
    }

    void add_source(vec3<real> &expected, std::size_t i, std::size_t j, real eps)
    {
        auto &[ex, ey, ez] = expected;
        const auto [dx, dy, dz] = math::grav::softened_accel(masses[j], pos.at(i), pos.at(j), eps, 2);
        ex += dx;
        ey += dy;
        ez += dz;
    }

    void compare_sources(std::size_t i, real eps)
    {
        constexpr auto tolerance = 16 * std::numeric_limits<real>::epsilon();
        vec3<real> expected{};
        for (std::size_t j = 0; j < 3; ++j)
        {
            if (i != j)
            {
                add_source(expected, i, j, eps);
            }
        }
        expect_acceleration(i, expected, tolerance);
    }

    void expect_acceleration(std::size_t i, vec3<real> expected, real tolerance)
    {
        auto &[ex, ey, ez] = expected;
        const auto [ax, ay, az] = acc.at(i);
        EXPECT_NEAR(ax, ex, tolerance);
        EXPECT_NEAR(ay, ey, tolerance);
        EXPECT_NEAR(az, ez, tolerance);
    }

    /** Irregular positions and masses, including a tracer and two bodies at the same place. */
    void prepare_cluster(std::size_t n)
    {
        resize_fields(n);
        std::mt19937_64 generator(n);
        std::uniform_real_distribution<real> uniform(-1, 1);
        for (std::size_t i = 0; i < n; ++i)
        {
            pos.set(i, {uniform(generator), uniform(generator), uniform(generator)});
            masses[i] = std::abs(uniform(generator));
        }
        masses[1] = 0;
        pos.set(n - 1, pos.at(0));
    }

    /** Store both updates after every pair. The library keeps body i in local variables for a whole row. */
    vec3_soa<real> pairwise(real softening)
    {
        using calc = math::grav::constant_type<real>;
        const calc eps = softening;
        vec3_soa<real> expected;
        expected.resize(pos.size());
        const auto &[x, y, z] = pos;
        auto &[ax, ay, az] = expected;
        for (std::size_t i = 0; i < pos.size(); ++i)
        {
            for (std::size_t j = i + 1; j < pos.size(); ++j)
            {
                const calc dx = calc{x[j]} - x[i], dy = calc{y[j]} - y[i], dz = calc{z[j]} - z[i];
                const calc scale = nbody::detail::pair_scale(dx, dy, dz, calc{2}, eps * eps);
                const calc ai = scale * masses[j], aj = scale * masses[i];
                ax[i] += ai * dx;
                ay[i] += ai * dy;
                az[i] += ai * dz;
                ax[j] -= aj * dx;
                ay[j] -= aj * dy;
                az[j] -= aj * dz;
            }
        }
        return expected;
    }

    void reject_aliasing()
    {
        const std::span<const real> source_masses{masses};
        EXPECT_THROW(nbody::direct_acceleration(pos, source_masses, pos, 1, real{0}), std::invalid_argument);
        const std::span<const real> alias{acc.x};
        EXPECT_THROW(nbody::direct_acceleration(pos, alias, acc, 1, real{0}), std::invalid_argument);
    }

    void reject_mismatched_sizes()
    {
        acc.resize(1);
        EXPECT_THROW(evaluate(), std::invalid_argument);
        acc.resize(2);
        masses.pop_back();
        EXPECT_THROW(evaluate(), std::invalid_argument);
    }

    void reject_invalid_config()
    {
        const std::span<const real> source_masses{masses};
        EXPECT_THROW(nbody::direct_acceleration(pos, source_masses, acc, 0, real{0}), std::invalid_argument);
        EXPECT_THROW(evaluate(-1), std::invalid_argument);
    }
};

using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(DirectGravityTest, Scalars);

/// Cover complete SIMD blocks and every possible number of bodies left over after them.
TYPED_TEST(DirectGravityTest, SoftenedRowsAgreeWithPairs)
{
    using real = TypeParam;
    constexpr real eps = 0.05;
    for (std::size_t n : {8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 64, 257})
    {
        this->prepare_cluster(n);
        this->evaluate(eps);
        const auto expected = this->pairwise(eps);

        /* Rounding depends on the sizes that were added, not on a total that may nearly cancel. */
        double largest = 0;
        for (std::size_t i = 0; i < n; ++i)
        {
            const auto [x, y, z] = expected.at(i);
            largest = std::max(largest, std::hypot(double{x}, double{y}, double{z}));
        }
        const auto tolerance = static_cast<real>(n * std::numeric_limits<real>::epsilon() * largest);
        std::array<double, 3> force{};
        for (std::size_t i = 0; i < n; ++i)
        {
            this->expect_acceleration(i, expected.at(i), tolerance);
            const auto [x, y, z] = this->acc.at(i);
            const double m = this->masses[i];
            auto &[fx, fy, fz] = force;
            fx += m * x;
            fy += m * y;
            fz += m * z;
        }
        /* Equal and opposite pair forces leave no net force on the system. */
        for (double component : force)
        {
            EXPECT_NEAR(component, 0, n * tolerance) << n;
        }
    }
}

/// Small softened systems and all unsoftened ones keep every bit of a plain pair loop.
TYPED_TEST(DirectGravityTest, RowsWithoutSimdMatchPairsExactly)
{
    using real = TypeParam;
    const auto expect_exact = [this](std::size_t n, real softening) {
        this->evaluate(softening);
        const auto expected = this->pairwise(softening);
        for (std::size_t i = 0; i < n; ++i)
        {
            EXPECT_EQ(this->acc.at(i), expected.at(i)) << n;
        }
    };
    for (std::size_t n = 2; n < nbody::detail::min_softened_row_bodies; ++n)
    {
        this->prepare_cluster(n);
        expect_exact(n, real{0.05});
    }

    constexpr std::size_t unsoftened = 17;
    this->prepare_cluster(unsoftened);
    /* Without softening the last body needs a place of its own. */
    this->pos.set(unsoftened - 1, {2, 0, 0});
    expect_exact(unsoftened, 0);
}

/* These rules do not depend on the number type, so each one is checked once. */
using DirectGravityRules = DirectGravityTest<double>;

TEST_F(DirectGravityRules, EmptyAndSingleBodyClearOutput)
{
    for (std::size_t n : {0u, 1u})
    {
        resize_fields(n);
        evaluate();
        EXPECT_EQ(acc.size(), n);
        if (n == 1)
        {
            EXPECT_TRUE(astro::numeric::zero(acc.at(0)));
        }
    }
}

TEST_F(DirectGravityRules, PairBalancesForcesAndReusesStorage)
{
    const auto *storage = acc.x.data();
    for (int step = 0; step < 2; ++step)
    {
        evaluate();
        EXPECT_EQ(acc.x.data(), storage);
        expect_balanced_pair();
    }
}

TEST_F(DirectGravityRules, TracerFeelsGravityWithoutBackReaction)
{
    masses[0] = 0;
    evaluate();
    EXPECT_EQ(acc.x[0], 1.5);
    EXPECT_TRUE(astro::numeric::zero(acc.at(1)));
    masses = {2, 0};
    evaluate();
    EXPECT_TRUE(astro::numeric::zero(acc.at(0)));
    EXPECT_EQ(acc.x[1], -1);
}

TEST_F(DirectGravityRules, SoftenedPairsMatchIndependentSourceSummation)
{
    prepare_triple();
    constexpr double eps = 0.5;
    evaluate(eps);
    for (std::size_t i = 0; i < 3; ++i)
    {
        compare_sources(i, eps);
    }
}

TEST_F(DirectGravityRules, RejectsInvalidStorageBeforeWriting)
{
    reject_aliasing();
    reject_mismatched_sizes();
    masses.push_back(3);
    pos.z.clear();
    EXPECT_THROW(evaluate(), std::invalid_argument);
    EXPECT_EQ(acc.x[0], 7);
}

TEST_F(DirectGravityRules, RejectsInvalidPhysicalInputsBeforeWriting)
{
    reject_invalid_config();
    masses[0] = -1;
    EXPECT_THROW(evaluate(), std::invalid_argument);
    masses[0] = 2;
    pos.y[1] = std::numeric_limits<double>::quiet_NaN();
    EXPECT_THROW(evaluate(), std::invalid_argument);
    EXPECT_EQ(acc.x[0], 7);
}

/// Both loops find a collision: the pair loop of small systems and the unsoftened loop of large ones.
TEST_F(DirectGravityRules, CoincidentBodiesRequireSoftening)
{
    pos.set(1, {});
    EXPECT_THROW(evaluate(), std::domain_error);
    evaluate(0.25);
    EXPECT_TRUE(numeric::zero(acc.at(0)));
    EXPECT_TRUE(numeric::zero(acc.at(1)));

    prepare_cluster(64);
    EXPECT_THROW(evaluate(), std::domain_error);
    EXPECT_NO_THROW(evaluate(0.05));
    EXPECT_TRUE(numeric::finite(acc.at(0)));
}
} // namespace
