#include "core/simulation/trajectory/trajectory.h"

#include <array>
#include <gtest/gtest.h>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>

namespace
{
using namespace astro;
using Id = particle::particle_id;

/* The number type does not matter here, so every rule is checked in double. */
class TrajectoryTest : public ::testing::Test
{
  protected:
    std::array<Id, 2> ids{Id{19}, Id{3}};
    ode::state<double> state;

    void SetUp() override
    {
        state.resize(2);
        state.pos.set(0, {1, 2, 3});
        state.pos.set(1, {4, 5, 6});
        state.vel.set(1, {7, 8, 9});
    }
};

TEST_F(TrajectoryTest, DiagnosticSettingsDefaultWhenRunSettingsAreMissing)
{
    nbody::trajectory<double> history(ids);
    EXPECT_EQ(history.diagnostic_settings(), nbody::diagnostic_options{});
    history.set_metadata({});
    EXPECT_EQ(history.diagnostic_settings(), nbody::diagnostic_options{});
}

TEST_F(TrajectoryTest, ManualDiagnosticsValidateBeforeChangingHistory)
{
    nbody::trajectory<double> history(ids);
    const nbody::diagnostic_options options{.save_every = 2};
    const nbody::run_counts counts{.rejected = 2, .evaluations = 9};
    EXPECT_THROW(history.append_diagnostic(1, 0, counts, options), std::invalid_argument);
    EXPECT_EQ(history.diagnostic_settings().save_every, 0u);
    history.append_diagnostic(1, 0.5, counts, options);
    EXPECT_EQ(history.diagnostic_settings(), options);
    EXPECT_THROW(history.append_diagnostic(2, 0.5, counts, {.save_every = 3}), std::invalid_argument);
    EXPECT_THROW(history.append_diagnostic(2, 0.5, {.rejected = 1, .evaluations = 9}, options), std::invalid_argument);
    EXPECT_THROW(history.append_diagnostic(2, 0.5, {.rejected = 2, .evaluations = 8}, options), std::invalid_argument);
    EXPECT_THROW(history.append_diagnostic(std::numeric_limits<double>::infinity(), 0.5, counts, options),
                 std::invalid_argument);
    history.append_diagnostic(2, 0.5, counts, options);
    EXPECT_EQ(history.diagnostics().times.size(), 2u);
}

TEST_F(TrajectoryTest, DiagnosticBufferReusesOnlySelectedColumns)
{
    nbody::diagnostic_history<double> data;
    const nbody::diagnostic_options options{.save_every = 1, .evaluations = false};
    data.reserve(32, options);
    data.append(1, 1, {}, options);
    data.clear();
    const auto &[times, timesteps, evaluations, rejections] = data;
    EXPECT_TRUE(times.empty() && timesteps.empty() && evaluations.empty() && rejections.empty());
    EXPECT_GE(times.capacity(), 32u);
    EXPECT_GE(timesteps.capacity(), 32u);
    EXPECT_EQ(evaluations.capacity(), 0u);
    EXPECT_GE(rejections.capacity(), 32u);
}

TEST_F(TrajectoryTest, OwnsSamplesAndPreservesParticleOrder)
{
    nbody::trajectory<double> history(ids);
    EXPECT_EQ(history.frame_count(), 0u);
    EXPECT_EQ(history.particle_count(), 2u);
    EXPECT_FALSE(history.has_velocities());
    history.append(-1, state);
    ids[0] = Id{5};
    state.pos.x[0] = 99;
    EXPECT_EQ(history.ids()[0], Id{19});
    EXPECT_EQ(history.position(0, Id{19}).x, 1);
    EXPECT_EQ(history.position(0, Id{3}).z, 6);
    EXPECT_EQ(history.frame(0).time, -1);
    EXPECT_FALSE(history.frame(0).velocities);
    EXPECT_THROW((void)history.velocity(0, Id{3}), std::logic_error);
    EXPECT_THROW((void)history.position(0, Id{5}), std::out_of_range);
    EXPECT_THROW((void)history.frame(1), std::out_of_range);
}

TEST_F(TrajectoryTest, TransferredChunksPreserveFrameAlignment)
{
    nbody::trajectory<double> history(ids);
    using Access = nbody::detail::trajectory_access;
    nbody::detail::chunk_type<double> chunk;
    chunk.times = {1};
    EXPECT_THROW(Access::append(history, std::move(chunk)), std::invalid_argument);
    chunk.positions = state.pos;
    const auto *coordinates = chunk.positions.x.data();
    Access::append(history, std::move(chunk));
    EXPECT_EQ(history.frame(0).positions.x.data(), coordinates);

    nbody::detail::chunk_type<double> next;
    next.times = {2};
    next.positions = state.pos;
    EXPECT_THROW(Access::append(history, std::move(next)), std::invalid_argument);
    history.append(2, state);
    EXPECT_EQ(history.frame_count(), 2u);
}

TEST_F(TrajectoryTest, FramesAndPathsCrossChunkBoundaries)
{
    nbody::trajectory<double> history(ids, true);
    history.append(0, state);
    const auto first = history.frame(0);
    for (std::size_t i = 1; i <= 8192; ++i)
    {
        state.pos.y[1] = static_cast<double>(5 + i);
        state.vel.z[1] = static_cast<double>(9 + i);
        history.append(static_cast<double>(i), state);
    }
    EXPECT_EQ(history.frame_count(), 8193u);
    EXPECT_EQ(first.positions.y.data(), history.frame(0).positions.y.data());
    EXPECT_EQ(first.positions.y[1], 5);
    ASSERT_TRUE(first.velocities);
    EXPECT_EQ(first.velocities->z[1], 9);
    EXPECT_EQ(history.velocity(4096, Id{3}).z, 4105);
    EXPECT_EQ(history.frame(8192).time, 8192);
    const auto path = history.path(Id{3});
    EXPECT_EQ(path.size(), history.frame_count());
    std::size_t index = 0;
    for (const auto point : path)
    {
        EXPECT_EQ(point.y, 5 + index);
        ++index;
    }
}

TEST_F(TrajectoryTest, CopiedPartialChunkGrowsIndependently)
{
    nbody::trajectory<double> original(ids, true);
    original.append(0, state);
    auto copy = original;
    state.vel.x[1] = 42;
    copy.append(1, state);
    EXPECT_EQ(original.frame_count(), 1u);
    EXPECT_EQ(copy.frame(0).velocities->at(1).x, 7);
    EXPECT_EQ(copy.frame(1).velocities->at(1).x, 42);
}

TEST_F(TrajectoryTest, SubscriptMatchesNamedAccessors)
{
    nbody::trajectory<double> history(ids, true);
    /* Two particles with velocities fill a chunk after 4096 frames, so this crosses a boundary. */
    constexpr std::size_t frames = 4100;
    for (std::size_t i = 0; i < frames; ++i)
    {
        state.pos.set(1, {static_cast<double>(i), 5, 6});
        state.vel.set(1, {7, static_cast<double>(i), 9});
        history.append(static_cast<double>(i), state);
    }
    for (const std::size_t i : {0uz, 4095uz, 4096uz, frames - 1})
    {
        for (const auto id : history.ids())
        {
            const auto [position, velocity] = history[i, id];
            EXPECT_EQ(position, history.position(i, id)) << i;
            ASSERT_TRUE(velocity.has_value());
            EXPECT_EQ(*velocity, history.velocity(i, id)) << i;
        }
    }
    const auto sample = history[4096, Id{3}];
    EXPECT_EQ(sample.position, (vec3<double>{4096, 5, 6}));
    EXPECT_EQ(sample.velocity, (vec3<double>{7, 4096, 9}));
}

TEST_F(TrajectoryTest, SubscriptHandlesMissingVelocitiesAndBadIndices)
{
    nbody::trajectory<double> history(ids);
    EXPECT_THROW((void)(history[0, Id{3}]), std::out_of_range);
    history.append(0, state);
    const auto [position, velocity] = history[0, Id{3}];
    EXPECT_EQ(position, (vec3<double>{4, 5, 6}));
    EXPECT_FALSE(velocity.has_value());
    EXPECT_THROW((void)history.velocity(0, Id{3}), std::logic_error);
    EXPECT_THROW((void)(history[1, Id{3}]), std::out_of_range);

    /* An unknown particle fails exactly as it does in position(). */
    const auto message = [](auto read) -> std::string {
        try
        {
            read();
        }
        catch (const std::exception &error)
        {
            return error.what();
        }
        return "no exception";
    };
    const auto expected = message([&] { (void)history.position(0, Id{4}); });
    EXPECT_NE(expected, "no exception");
    EXPECT_EQ(message([&] { (void)(history[0, Id{4}]); }), expected);
}

TEST_F(TrajectoryTest, RejectsInvalidSelectionsAndSamples)
{
    using History = nbody::trajectory<double>;
    EXPECT_THROW((void)History(std::span<const Id>{}), std::invalid_argument);
    const std::array duplicates{Id{3}, Id{19}, Id{3}};
    EXPECT_THROW((void)History(duplicates), std::invalid_argument);
    History history(ids, true);
    history.append(1, state);
    EXPECT_THROW(history.append(1, state), std::invalid_argument);
    EXPECT_THROW(history.append(0, state), std::invalid_argument);
    EXPECT_THROW(history.append(std::numeric_limits<double>::infinity(), state), std::invalid_argument);
    state.vel.z.clear();
    EXPECT_THROW(history.append(2, state), std::invalid_argument);
    state.resize(3);
    EXPECT_THROW(history.append(2, state), std::invalid_argument);
    EXPECT_EQ(history.frame_count(), 1u);
    state.resize(2);
    history.append(2, state);
    EXPECT_EQ(history.frame_count(), 2u);
}
} // namespace
