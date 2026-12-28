/* Verify ordered storage, validation and ID lifetime. */
#include "core/particle/particle_batch.h"

#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace
{
using namespace astro;

/* The number type does not matter here, so every rule is checked in double. */
class ParticleBatchTest : public ::testing::Test
{
  protected:
    particle::particle_batch<double> batch;
    const particle::particle<double> body{"Mars", 1, 2, {3, 4, 5}, {6, 7, 8}};

    void expect_reserved_body(particle::particle_id id)
    {
        ASSERT_EQ(batch.size(), 1u);
        EXPECT_EQ(batch.slot_for(id), 0u);
        EXPECT_EQ(batch.names().front(), "Mars");
        EXPECT_EQ(batch.initial_state().vel.z.front(), 8);
    }

    void reject(const particle::particle<double> &candidate)
    {
        EXPECT_FALSE(valid_particle(candidate));
        EXPECT_THROW(batch.add(candidate), std::invalid_argument);
        EXPECT_EQ(batch.size(), 1u);
    }

    void reject_invalid_properties(double invalid)
    {
        auto candidate = body;
        candidate.mass = invalid;
        reject(candidate);
        candidate = body;
        candidate.radius = invalid;
        reject(candidate);
    }

    void reject_invalid_coordinates(double infinity, double nan)
    {
        auto candidate = body;
        candidate.position.z = infinity;
        reject(candidate);
        candidate = body;
        candidate.velocity.y = nan;
        reject(candidate);
    }

    void expect_aligned_fields()
    {
        ASSERT_EQ(batch.size(), 3u);
        ASSERT_EQ(batch.ids().size(), 3u);
        ASSERT_EQ(batch.names().size(), 3u);
        ASSERT_EQ(batch.masses().size(), 3u);
        ASSERT_EQ(batch.radii().size(), 3u);
    }

    void expect_survivors(particle::particle_id first, particle::particle_id mars, particle::particle_id last)
    {
        EXPECT_EQ(batch.ids()[0], first);
        EXPECT_EQ(batch.ids()[1], mars);
        EXPECT_EQ(batch.ids()[2], last);
        EXPECT_EQ(batch.slot_for(mars), 1u);
        EXPECT_EQ(batch.slot_for(last), 2u);
    }

    void expect_mars(particle::particle_id mars)
    {
        ASSERT_TRUE(valid_size(batch.initial_state()));
        ASSERT_EQ(batch.initial_state().size(), 3u);
        const auto [name, mass, radius, pos, vel] = get_particle(batch, mars);
        EXPECT_EQ(name, "Mars");
        EXPECT_EQ(mass, 1);
        EXPECT_EQ(radius, 2);
        expect_coordinates(pos, vel);
    }

    void expect_coordinates(vec3<double> pos, vec3<double> vel)
    {
        EXPECT_EQ(pos.x, 3);
        EXPECT_EQ(pos.y, 4);
        EXPECT_EQ(pos.z, 5);
        EXPECT_EQ(vel.x, 6);
        EXPECT_EQ(vel.y, 7);
        EXPECT_EQ(vel.z, 8);
    }

    void expect_missing_ids(particle::particle_id removed)
    {
        for (const auto id : {removed, particle::particle_id{99}})
        {
            EXPECT_EQ(batch.erase(id), std::nullopt);
            EXPECT_THROW((void)batch.slot_for(id), std::out_of_range);
            EXPECT_THROW((void)get_particle(batch, id), std::out_of_range);
        }
    }

    void empty_pair(particle::particle_id first)
    {
        const auto last = batch.add(body);
        EXPECT_EQ(batch.erase(last), 1u);
        EXPECT_EQ(batch.erase(first), 0u);
        EXPECT_TRUE(is_empty(batch));
    }
};

TEST_F(ParticleBatchTest, ReservationPreservesSizeAndContents)
{
    batch.reserve(4);
    EXPECT_TRUE(is_empty(batch));
    const auto id = batch.add(body);
    batch.reserve(0);
    batch.reserve(8);
    expect_reserved_body(id);
}

TEST_F(ParticleBatchTest, AcceptsUnnamedZeroMassTracers)
{
    const particle::particle<double> tracer{};
    ASSERT_TRUE(valid_particle(tracer));
    const auto id = batch.add(tracer);
    EXPECT_EQ(id.value, 0u);
    const auto copy = get_particle(batch, id);
    EXPECT_TRUE(copy.name.empty());
    EXPECT_EQ(copy.mass, 0);
    EXPECT_EQ(copy.radius, 0);
}

TEST_F(ParticleBatchTest, InvalidInputsDoNotConsumeIds)
{
    batch.add(body);
    const auto infinity = std::numeric_limits<double>::infinity();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    for (const auto invalid : {-1., infinity, nan})
    {
        reject_invalid_properties(invalid);
    }
    reject_invalid_coordinates(infinity, nan);
    EXPECT_EQ(batch.add(body).value, 1u);
}

TEST_F(ParticleBatchTest, MiddleErasePreservesOrderAndAllFields)
{
    const auto first = batch.add({"Sun", 12});
    const auto removed = batch.add({"Earth", 3});
    const auto mars = batch.add(body);
    const auto last = batch.add({"Tracer", 0});
    ASSERT_EQ(batch.erase(removed), 1u);
    ASSERT_NO_FATAL_FAILURE(expect_aligned_fields());
    expect_survivors(first, mars, last);
    expect_mars(mars);
}

TEST_F(ParticleBatchTest, UnknownAndErasedIdsCannotAddressSurvivors)
{
    const auto removed = batch.add(body);
    const auto survivor = batch.add(body);
    ASSERT_EQ(batch.erase(removed), 0u);
    expect_missing_ids(removed);
    EXPECT_EQ(batch.size(), 1u);
    EXPECT_EQ(batch.slot_for(survivor), 0u);
}

TEST_F(ParticleBatchTest, EmptyingAndReservingDoNotRecycleIds)
{
    const auto first = batch.add(body);
    empty_pair(first);
    batch.reserve(2);
    const auto next = batch.add(body);
    EXPECT_EQ(next.value, 2u);
    EXPECT_EQ(batch.slot_for(next), 0u);
    EXPECT_FALSE(batch.erase(first));
}

/** Restore massless particles named after their position in `ids`. */
template <typename real> auto restore(const std::vector<particle::particle_id> &ids)
{
    return particle::particle_batch<real>::restore(units::si, ids, [](std::size_t i) {
        return particle::particle<real>{std::to_string(i)};
    });
}

/* restore() is a template of its own, so only a float test makes the compiler build it for float. */
template <typename real> class RestoredBatchTest : public ::testing::Test
{
};
using Scalars = ::testing::Types<float, double>;
TYPED_TEST_SUITE(RestoredBatchTest, Scalars);

TYPED_TEST(RestoredBatchTest, ParticlesAreStoredByIncreasingId)
{
    auto batch = restore<TypeParam>({{7}, {2}, {5}});
    ASSERT_EQ(batch.size(), 3u);
    EXPECT_EQ(batch.names()[batch.slot_for({7})], "0");
    EXPECT_EQ(batch.names()[batch.slot_for({2})], "1");
    EXPECT_EQ(batch.names()[batch.slot_for({5})], "2");
    EXPECT_EQ(batch.slot_for({2}), 0u);
    EXPECT_THROW((void)batch.slot_for({3}), std::out_of_range);
    EXPECT_EQ(batch.add({"Next", 1}).value, 8u);
}

/** Memory must depend on the number of particles and never on the size of an ID. */
TEST_F(ParticleBatchTest, RestoreChecksIds)
{
    constexpr auto limit = std::numeric_limits<std::size_t>::max();
    auto batch = restore<double>({{0}, {limit - 1}});
    EXPECT_EQ(batch.slot_for({limit - 1}), 1u);
    EXPECT_THROW(batch.add(body), std::length_error);
    EXPECT_EQ(batch.size(), 2u);
    EXPECT_THROW((void)restore<double>({{limit}}), std::length_error);
    EXPECT_THROW((void)restore<double>({{4}, {1}, {4}}), std::invalid_argument);
}
} // namespace
