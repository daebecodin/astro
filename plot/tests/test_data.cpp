#include "plot.h"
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
            return figure::d2().line(time, series("Energy", std::vector<double>{4, 5, 6}))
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
        auto fig = figure::d2().line(time, kinetic)
                               .line(time, series("Potential", e))
                               .line(time, series("Total", e))
                               .animate(time);
        const auto other = figure::d2().line(time, kinetic);
        for (const auto& line : fig.lines())
            EXPECT_EQ(line->x.values().data(), time.values().data());
        EXPECT_EQ(fig.times().data(), time.values().data());
        EXPECT_EQ(other.lines()[0]->y.values().data(), kinetic.values().data());
        EXPECT_EQ(fig.lines()[0]->y.name(), kinetic.name());
        EXPECT_EQ(fig.lines()[0]->y.unit(), kinetic.unit());
    }

    TEST(Series, KeepsCartesianOrderAndFocusInThreeDimensions)
    {
        constexpr double z[]{8, 9, 10};
        auto fig = figure::d3().line(series("X", t), series("Y", e), series("Z", z)).focus("Z", 2);
        const auto [xs, ys, zs] = fig.lines().front()->coordinates();
        EXPECT_EQ(xs.front(), -1);
        EXPECT_EQ(ys.front(), 3);
        EXPECT_EQ(zs.front(), 8);
        EXPECT_EQ(fig.focus()->index, 0u);
    }

    TEST(Series, RejectsInvalidShapesLabelsAndClocksWithoutChangingFigure)
    {
        constexpr double two[]{1, 2};
        const series time("Time", t), energy("Energy", e), short_data("Short", two);
        auto fig = figure::d2().line(time, energy).animate(time);
        EXPECT_THROW(fig.line(time, short_data), std::invalid_argument);
        EXPECT_THROW(fig.line(time, energy), std::invalid_argument);
        EXPECT_THROW(fig.line(time, series("", e)), std::invalid_argument);
        EXPECT_THROW(figure::d3().line(time, energy, short_data), std::invalid_argument);
        EXPECT_THROW(fig.animate(short_data), std::invalid_argument);
        EXPECT_THROW(fig.animate({}), std::invalid_argument);
        EXPECT_EQ(fig.lines().size(), 1u);
        EXPECT_EQ(fig.times().data(), time.values().data());
    }
}
