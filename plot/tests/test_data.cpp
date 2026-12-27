/** @file
 * Verify immutable series storage, labels and sample alignment.
 */
#include "figure.h"
#include <gtest/gtest.h>

#include <limits>

namespace
{
    using plots::figure;
    using plots::series;

    constexpr double t[]{-1, 0, 2};
    constexpr double e[]{3, 4, 5};

    TEST(Series, PreservesMetadataAndDoublePrecision)
    {
        constexpr double input[]{1.0 + std::numeric_limits<double>::epsilon(),
                                 std::numeric_limits<double>::lowest()};
        const series energy("Kinetic energy", input, "J");
        const auto [name, unit] = energy.labels();
        EXPECT_EQ(&name, &energy.name());
        EXPECT_EQ(&unit, &energy.unit());
        EXPECT_EQ(energy.name(), "Kinetic energy");
        EXPECT_EQ(energy.unit(), "J");
        EXPECT_EQ(energy.size(), 2u);
        EXPECT_EQ(energy.values()[0], input[0]);
        EXPECT_EQ(energy.values()[1], input[1]);
        static_assert(std::same_as<decltype(energy.values()), std::span<const double>>);
    }

    TEST(Series, OwnsInputAfterCallerMutationAndDestruction)
    {
        const auto fig = [] {
            double input[]{1, 2, 3};
            const series time("Time", input, "s");
            input[0] = 99;
            return figure::xy().line(time, series("Energy", std::vector<double>{4, 5, 6}))
                               .animate(time);
        }();
        const auto& [label, x, y, z] = *fig.lines().front();
        EXPECT_EQ(label, "Energy");
        EXPECT_EQ(x.unit(), "s");
        EXPECT_EQ(x.front(), 1);
        EXPECT_EQ(y.values().back(), 6);
        EXPECT_TRUE(z.empty());
        EXPECT_EQ(fig.times().front(), 1);
    }

    TEST(Series, SharesOneTimeBufferAcrossSeriesPlaybackAndFigures)
    {
        const series time("Time", t, "s");
        const series kinetic("Kinetic", e, "J");
        auto fig = figure::xy().line(time, kinetic)
                               .line(time, series("Potential", e))
                               .line(time, series("Total", e))
                               .animate(time);
        const auto other = figure::xy().line(time, kinetic);
        for (const auto& line : fig.lines())
        {
            const auto& [label, x, y, z] = *line;
            EXPECT_EQ(x.values().data(), time.values().data());
        }
        EXPECT_EQ(fig.times().data(), time.values().data());
        const auto& [other_label, other_x, other_y, other_z] = *other.lines().front();
        const auto& [label, x, y, z] = *fig.lines().front();
        EXPECT_EQ(other_y.values().data(), kinetic.values().data());
        EXPECT_EQ(y.name(), kinetic.name());
        EXPECT_EQ(y.unit(), kinetic.unit());
    }

    TEST(Series, KeepsCartesianOrderAndFocusInThreeDimensions)
    {
        constexpr double z[]{8, 9, 10};
        auto fig = figure::xyz().line(series("X", t), series("Y", e), series("Z", z)).focus("Z", 2);
        const auto [xs, ys, zs] = fig.lines().front()->coordinates();
        EXPECT_EQ(xs.front(), -1);
        EXPECT_EQ(ys.front(), 3);
        EXPECT_EQ(zs.front(), 8);
        ASSERT_TRUE(fig.focus());
        const auto& [index, radius] = *fig.focus();
        EXPECT_EQ(index, 0u);
    }

    TEST(Series, RejectsInvalidShapesLabelsAndClocksWithoutChangingFigure)
    {
        constexpr double two[]{1, 2};
        const series time("Time", t), energy("Energy", e), short_data("Short", two);
        auto fig = figure::xy().line(time, energy).animate(time);
        EXPECT_THROW(fig.line(time, short_data), std::invalid_argument);
        EXPECT_THROW(fig.line(time, energy), std::invalid_argument);
        EXPECT_THROW(fig.line(time, series("", e)), std::invalid_argument);
        EXPECT_THROW(figure::xyz().line(time, energy, short_data), std::invalid_argument);
        EXPECT_THROW(fig.animate(short_data), std::invalid_argument);
        EXPECT_THROW(fig.animate({}), std::invalid_argument);
        EXPECT_EQ(fig.lines().size(), 1u);
        EXPECT_EQ(fig.times().data(), time.values().data());
    }
}

TEST(Series, TooltipSamples)
{
    constexpr double x[]{1,2}, y[]{3,4}, t[]{10,20};
    auto fig = plots::figure::xy().line("A", x, y).tooltip(plots::series("Time", t, "s"));
    EXPECT_THROW(fig.tooltip(plots::series("Time", plots::samples(t,1))), std::invalid_argument);
    const auto& [kind, ink, mapping] = fig.styles().front();
    ASSERT_NE(ink.tooltip(), nullptr);
    EXPECT_EQ(ink.tooltip()->values()[1], 20);
}
