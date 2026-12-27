/** @file
 * Exercise independent line and scatter datasets and their grouping rules.
 */
#include "figure.h"
#include <gtest/gtest.h>

namespace
{
    using namespace plots;
    constexpr double t[]{0, 1, 2}, x[]{1, 3, 5}, y[]{2, 4, 8}, short_x[]{1, 2};
    constexpr auto stroke = style().color(rgb(10, 50, 190)).width(2).marker(marker::down, 5);
    const series time("Time", t, "s"), energy("Energy", y, "J", stroke);

    template<class Fig, class Item>
    concept accepts_line = requires(Fig f, Item item) { f.line(item); };
    template<class Fig, class Item>
    concept accepts_scatter = requires(Fig f, Item item) { f.scatter(item); };

    using path = decltype(line("Orbit", t, x, y, stroke));
    using cloud = decltype(scatter(time, energy, stroke));
    static_assert(accepts_line<figure::builder<3>, path>);
    static_assert(!accepts_line<figure::builder<2>, path>);
    static_assert(!accepts_scatter<figure::builder<3>, path>);
    static_assert(accepts_scatter<figure::builder<2>, cloud>);
    static_assert(!accepts_line<figure::builder<2>, cloud>);
    static_assert(!accepts_scatter<figure::builder<3>, cloud>);

    TEST(Primitives, ConstructorStylesMergeWithoutMutatingSeries)
    {
        const auto item = line(time, energy, style().width(3));
        auto fig = figure::xy().line(item).color(red);
        auto other = figure::xy().line(time, energy);
        const auto& [kind, appearance, mapping] = fig.styles().front();
        EXPECT_EQ(appearance.color(), red);
        EXPECT_EQ(appearance.width(), 3);
        EXPECT_EQ(appearance.marker(), marker::down);
        EXPECT_EQ(fig.title(), "Energy vs Time");
        const auto& [label, xs, ys, zs] = *fig.lines().front();
        EXPECT_EQ(ys.values().data(), energy.values().data());
        const auto& [type, inherited, field] = other.styles().front();
        EXPECT_EQ(inherited.width(), 2);
        EXPECT_EQ(inherited.color(), stroke.color());
        EXPECT_EQ(energy.appearance().width(), 2);
        EXPECT_EQ(fig.lines().front(), item.data());
    }

    TEST(Primitives, IndependentScatterAndDirectCallsShareBehavior)
    {
        double input[]{1, 3, 5};
        auto points = scatter("Cloud", input, y, t, stroke).color_by(time);
        input[0] = 8;
        auto fig = figure::xyz().line("Path", x, y, t, stroke).scatter(points);
        auto direct = figure::xyz().scatter("Cloud", x, y, t, stroke).color_by(time);
        const auto& [name, xs, ys, zs] = *fig.lines().back();
        EXPECT_EQ(xs.front(), 1);
        EXPECT_EQ(points.name(), "Cloud");
        const auto& [kind, appearance, mapped] = fig.styles().back();
        const auto& [other, overrides, field] = direct.styles().back();
        EXPECT_EQ(kind, detail::primitive::scatter);
        EXPECT_EQ(kind, other);
        EXPECT_EQ(appearance.width(), overrides.width());
        ASSERT_TRUE(mapped && field);
        const auto& [scalar, bounds] = *mapped;
        EXPECT_EQ(scalar.values().data(), time.values().data());
        fig.color(blue);
        EXPECT_FALSE(mapped);
        auto again = figure::xyz().scatter(points);
        const auto& [type, original, preserved] = again.styles().front();
        EXPECT_TRUE(preserved);
    }

    TEST(Primitives, StyledSeriesAndSharedAxis)
    {
        const series a("A", x, stroke), b("B", y, style().color(orange));
        auto fig = figure::xy().scatter(time, group("Position", {a, b}), style().opacity(.5f));
        const auto& [kind, first, mapping] = fig.styles().front();
        const auto& [type, second, field] = fig.styles().back();
        EXPECT_EQ(kind, detail::primitive::scatter);
        EXPECT_EQ(first.color(), stroke.color());
        EXPECT_EQ(second.color(), orange);
        EXPECT_EQ(first.opacity(), .5f);
        EXPECT_EQ(second.opacity(), .5f);
        EXPECT_EQ(fig.title(), "Position vs Time");
    }

    TEST(Primitives, ValidateBeforeDrawing)
    {
        EXPECT_THROW((void)line("bad", x, short_x, stroke), std::invalid_argument);
        EXPECT_THROW((void)scatter("bad", x, y, short_x), std::invalid_argument);
        EXPECT_THROW((void)line("", x, y), std::invalid_argument);
        EXPECT_THROW((void)scatter("bad##label", x, y), std::invalid_argument);
        plots::scatter points("Cloud", x, y, stroke);
        EXPECT_THROW(points.color_by(series("Short", short_x)), std::invalid_argument);
        auto fig = figure::xy().line("Reference", t, x).color_by(time);
        EXPECT_THROW(fig.scatter(points.color_by(energy)), std::invalid_argument);
        EXPECT_EQ(fig.lines().size(), 1u);
    }

    TEST(IndependentGroups, BenchmarkCurvesHaveIndependentSamplesAndStyles)
    {
        const plots::line a("A", x, y, stroke);
        auto b = line("B", short_x, short_x, style().color(gray).marker(marker::diamond));
        const auto runs = group("Integrators", {a, b});
        auto fig = figure::xy().line(runs).loglog().xlabel("Error").ylabel("Runtime (s)");
        EXPECT_EQ(fig.lines().size(), 2u);
        EXPECT_EQ(fig.lines()[0], a.data());
        EXPECT_EQ(fig.lines()[1], b.data());
        const auto& [ka, first, ma] = fig.styles().front();
        const auto& [kb, second, mb] = fig.styles().back();
        EXPECT_EQ(first.marker(), marker::down);
        EXPECT_EQ(second.marker(), marker::diamond);
        EXPECT_EQ(second.color(), gray);
        EXPECT_THROW(fig.color_by(time), std::invalid_argument);
        EXPECT_FALSE(ma || mb);
        EXPECT_THROW(fig.animate(time), std::invalid_argument);
        fig.color(orange);
        EXPECT_EQ(first.color(), orange);
        EXPECT_EQ(second.color(), orange);
        auto copy = figure::xy().line(runs);
        const auto& [kind, original, mapped] = copy.styles().back();
        EXPECT_EQ(original.color(), gray);
    }

    TEST(IndependentGroups, MappedSpatialScatterPreservesFields)
    {
        auto a = scatter("A", t, x, y, stroke).color_by(time);
        auto b = scatter("B", short_x, short_x, short_x).color_by(series("Time", short_x, "s"));
        const auto clouds = group("Clouds", std::vector{a, b});
        auto fig = figure::xyz().scatter(clouds, style().opacity(.8f)).colorbar().focus("B", 1);
        const auto [label, limits, scaling] = fig.color_axis();
        EXPECT_EQ(label, "Time (s)");
        ASSERT_TRUE(limits);
        const auto [lo, hi] = *limits;
        EXPECT_EQ(lo, 0);
        EXPECT_EQ(hi, 2);
        const auto& [kind, appearance, field] = fig.styles().back();
        EXPECT_EQ(appearance.opacity(), .8f);
        EXPECT_TRUE(field);
        EXPECT_THROW(figure::xy().scatter(clouds), std::invalid_argument);
        EXPECT_THROW(figure::xyz().line(clouds), std::invalid_argument);
        EXPECT_THROW(figure::xy().scatter(time, clouds), std::invalid_argument);
    }

    TEST(IndependentGroups, RejectInvalidGroupsAtomically)
    {
        const auto a = line("A", x, y);
        const auto b = line("B", t, x);
        const auto runs = group("Runs", {a, b});
        EXPECT_THROW(group("Invalid", {a, a}), std::invalid_argument);
        EXPECT_THROW(group("", {a}), std::invalid_argument);
        auto fig = figure::xy().line(b);
        EXPECT_THROW(fig.line(runs), std::invalid_argument);
        EXPECT_EQ(fig.lines().size(), 1u);
        EXPECT_EQ(fig.styles().size(), 1u);
        EXPECT_EQ(fig.lines().front(), b.data());
        auto log = figure::xy().logx();
        EXPECT_THROW(log.line(runs), std::invalid_argument);
        EXPECT_TRUE(log.lines().empty());
        const auto mixed = group("Units", {line("A", x, y).color_by(time),
                                          line("B", t, x).color_by(energy)});
        auto plain = figure::xy();
        EXPECT_THROW(plain.line(mixed), std::invalid_argument);
        EXPECT_TRUE(plain.lines().empty());
        plain.line(mixed, style().color(black));
        const auto [label, range, scaling] = plain.color_axis();
        EXPECT_FALSE(range);
    }
}
