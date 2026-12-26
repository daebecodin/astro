#include "plot.h"
#include <gtest/gtest.h>

#include <limits>

namespace
{
    using namespace plots;
    constexpr double t[]{0, 1, 3};
    constexpr double k[]{2, 3, 2};
    constexpr double u[]{-5, -6, -5};
    const series clock_data("Time", t, "s");
    const series kinetic("Kinetic", k, "J");
    const series potential("Potential", u, "J");

    template<typename T>
    concept has_z = requires(T f) { f.zlabel("Z").zlim(1, 2).logz(); };
    template<typename T>
    concept has_group = requires(T f, const group& g) { f.line(clock_data, g); };
    template<typename T>
    concept has_loglog = requires(T f) { f.loglog(); };

    using flat = decltype(figure::d2());
    using spatial = decltype(figure::d3());
    static_assert(!has_z<flat> && has_z<spatial>);
    static_assert(has_group<flat> && !has_group<spatial>);
    static_assert(has_loglog<flat> && !has_loglog<spatial>);

    TEST(Group, SharedAxisSeparateLegendsAndPlayback)
    {
        auto energy = group("Energy", {kinetic, potential});
        auto fig = figure::d2().line(clock_data, energy).animate(clock_data).focus("Potential", 2);
        EXPECT_EQ(fig.title(), "Energy vs Time");
        EXPECT_EQ(fig.xaxis().label, "Time (s)");
        EXPECT_EQ(fig.yaxis().label, "Energy (J)");
        ASSERT_EQ(fig.lines().size(), 2u);
        EXPECT_EQ(fig.lines()[0]->label, "Kinetic");
        EXPECT_EQ(fig.lines()[1]->label, "Potential");
        EXPECT_EQ(fig.focus()->index, 1u);
        EXPECT_EQ(fig.lines()[1]->y.values().data(), potential.values().data());
        for (const auto& line : fig.lines())
            EXPECT_EQ(line->x.values().data(), fig.times().data());
    }

    TEST(Group, ReferenceAndManualOverridesInEitherOrder)
    {
        const group energy("Energy", {kinetic, potential});
        const series ref("Reference", k, "J");
        auto a = figure::d2().line(clock_data, ref).line(clock_data, energy);
        auto b = figure::d2().line(clock_data, energy).line(clock_data, ref);
        EXPECT_EQ(a.yaxis().label, "Energy (J)");
        EXPECT_EQ(b.yaxis().label, a.yaxis().label);
        auto c = figure::d2().title("Custom").ylabel("E").line(clock_data, energy).xlabel("t");
        EXPECT_EQ(c.title(), "Custom");
        EXPECT_EQ(c.yaxis().label, "E");
        EXPECT_EQ(c.xaxis().label, "t");
    }

    TEST(Group, RejectsInvalidMembersAndRollsBackOnConflict)
    {
        constexpr double one[]{1};
        EXPECT_THROW(group("Empty", {}), std::invalid_argument);
        EXPECT_THROW(group("", {kinetic}), std::invalid_argument);
        EXPECT_THROW(group("Energy", {kinetic, kinetic}), std::invalid_argument);
        EXPECT_THROW(group("Energy", {kinetic, clock_data}), std::invalid_argument);
        EXPECT_THROW(group("Energy", {kinetic, series("Other", one, "J")}), std::invalid_argument);
        auto fig = figure::d2().line(clock_data, potential);
        EXPECT_THROW(fig.line(clock_data, group("Energy", {kinetic, potential})), std::invalid_argument);
        EXPECT_EQ(fig.lines().size(), 1u);
        EXPECT_EQ(fig.yaxis().label, "Potential (J)");
        EXPECT_EQ(fig.title(), "Potential vs Time");
    }

    TEST(Axes, SingleSeriesAndUngroupedFallbacks)
    {
        auto fig = figure::d2().line(clock_data, kinetic);
        EXPECT_EQ(fig.title(), "Kinetic vs Time");
        EXPECT_EQ(fig.yaxis().label, "Kinetic (J)");
        fig.line(clock_data, potential);
        EXPECT_EQ(fig.yaxis().label, "J");
        EXPECT_TRUE(fig.title().empty());
        EXPECT_THROW(fig.line(clock_data, series("Other", k, "kJ")), std::invalid_argument);
        const auto raw = figure::d3().line("Path", t, k, u);
        EXPECT_EQ(raw.xaxis().label, "X");
        EXPECT_EQ(raw.yaxis().label, "Y");
        EXPECT_EQ(raw.zaxis().label, "Z");
    }

    TEST(Axes, ThreeDimensionalLimitsAndScaling)
    {
        auto fig = figure::d3().xlim(-1, 4).ylim(-7, 1).zlim(1, 5)
                               .line("Curve", t, u, k).zlabel("Height").fit().logz();
        EXPECT_EQ(fig.xaxis().range->lower, -1);
        EXPECT_EQ(fig.yaxis().range->upper, 1);
        EXPECT_EQ(fig.zaxis().label, "Height");
        EXPECT_EQ(fig.zaxis().scaling, scale::logarithmic);
        EXPECT_TRUE(fig.auto_fit());
        EXPECT_THROW(fig.equal(), std::invalid_argument);
        EXPECT_TRUE(figure::d2().equal().line("Orbit", k, u).equal_scale());
    }

    TEST(Axes, RejectsInvalidLimitsAndLogDataInEitherOrder)
    {
        auto fig = figure::d2().line("Signed", k, u);
        EXPECT_THROW(fig.xlim(1, 1), std::invalid_argument);
        EXPECT_THROW(fig.ylim(2, 1), std::invalid_argument);
        EXPECT_THROW(fig.ylim(1, std::numeric_limits<double>::infinity()), std::invalid_argument);
        EXPECT_THROW(fig.loglog(), std::invalid_argument);
        EXPECT_EQ(fig.xaxis().scaling, scale::linear);
        EXPECT_THROW(fig.xlim(0, 1).logx(), std::invalid_argument);
        EXPECT_THROW(figure::d2().logy().ylim(0, 2), std::invalid_argument);
        EXPECT_THROW(figure::d2().logx().line("Zero", t, k), std::invalid_argument);
        EXPECT_THROW(figure::d2().equal().logy(), std::invalid_argument);
        auto positive = figure::d2().line("Positive", k, k).loglog();
        EXPECT_EQ(positive.xaxis().scaling, scale::logarithmic);
        EXPECT_EQ(positive.yaxis().scaling, scale::logarithmic);
        EXPECT_THROW(positive.focus("Positive", 1), std::invalid_argument);
    }
}
