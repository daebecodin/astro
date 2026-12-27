/** @file
 * Verify theme, tick, interface and legend configuration.
 */
#include "figure.h"
#include "backend/stroke.h"
#include <gtest/gtest.h>

namespace
{
    using namespace plots;
    template<class T> concept has_plane = requires(T fig) { fig.xyplane(0); };
    template<class T> concept has_line = requires(T fig) { fig.hline(0); };
    static_assert(has_plane<figure::builder<3>> && !has_plane<figure::builder<2>>);
    static_assert(has_line<figure::builder<2>> && !has_line<figure::builder<3>>);
    constexpr double x[]{1,2,3}, y[]{-1,0,1};

    TEST(Config, ControlsDefaultAndExplicitOverrides)
    {
        const config plain{};
        EXPECT_FALSE(plain.panel() || plain.controls() || plain.tooltip());
        const config research{.interface = true};
        EXPECT_TRUE(research.panel() && research.controls() && research.tooltip());
        const config overrides{.interface = true, .playback = false, .overlay = false};
        EXPECT_TRUE(overrides.panel());
        EXPECT_FALSE(overrides.controls() || overrides.tooltip());
        const config isolated{.playback = true};
        EXPECT_TRUE(isolated.controls());
        EXPECT_FALSE(isolated.panel() || isolated.tooltip());
    }

    TEST(Config, AxisSettingsAndReferences)
    {
        const auto guide = hline(0, "Zero", style().pattern(pattern::dashed)).legend();
        const auto fig = figure::xy().line("Signal", x, y).symlogy().hline(guide).vline(1)
            .yticks({-1, 0, 1}, {"Low", "Center", "High"}).yformat(format::scientific, 3)
            .ybounds(-4, 4).yzoom(.1, 8).inverty().fity(false);
        EXPECT_EQ(fig.lines().size(), 1u);
        ASSERT_EQ(fig.guides().size(), 2u);
        const auto& [axis, value, label, ink, listed] = fig.guides().front();
        EXPECT_EQ(axis, 1u);
        EXPECT_TRUE(listed);
        EXPECT_EQ(ink.pattern(), pattern::dashed);
        auto copy = fig;
        const auto& [fit, invert, bounds, zoom, ticks, numbers] = copy.options(1);
        ASSERT_TRUE(ticks && numbers && bounds && zoom);
        EXPECT_STREQ(ticks->strings()[1], "Center");
        EXPECT_TRUE(invert);
        EXPECT_EQ(fit, false);
        const auto [mode, precision] = *numbers;
        EXPECT_EQ(mode, format::scientific);
        EXPECT_EQ(precision, 3);
        EXPECT_DOUBLE_EQ(detail::interpolate(-10, 10, .5, scale::symlog), 0);
        EXPECT_THROW(figure::xy().symlogx().equal(), std::invalid_argument);
        EXPECT_THROW(figure::xy().xticks({1,2},{"one"}), std::invalid_argument);
        EXPECT_THROW(figure::xy().xticks({0,1}).logx(), std::invalid_argument);
        EXPECT_THROW(figure::xy().hline(0).logy(), std::invalid_argument);
        EXPECT_THROW(figure::xy().logy().hline(0), std::invalid_argument);
        EXPECT_THROW(text_style().angle(NAN), std::invalid_argument);
        EXPECT_THROW(figure::xy().xformat(format::fixed, 18), std::invalid_argument);
        EXPECT_THROW(figure::xyz().box_scale(1,0,1), std::invalid_argument);
        EXPECT_THROW(figure::xyz().xyplane(NAN), std::invalid_argument);
    }

    TEST(Config, PointArraysAndScalarSize)
    {
        const auto item = scatter("Cloud", x, y).points({.colors = {red,green,blue}})
            .size_by(series("Mass", x), 2, 8);
        const auto fig = figure::xy().scatter(item);
        const auto& [kind, ink, mapped] = fig.styles().front();
        ASSERT_NE(ink.points(), nullptr);
        const auto& [colors, fills, edges, sizes, opacity] = *ink.points();
        EXPECT_EQ(sizes, (std::vector<float>{2,5,8}));
        EXPECT_EQ(colors.front(), red);
        const auto direct = figure::xy().scatter("A", x, y).points({.edges = {blue,white,black}})
            .size_by(series("Signal", y), 1, 7);
        const auto& [type, appearance, field] = direct.styles().front();
        ASSERT_NE(appearance.points(), nullptr);
        const auto& [base, fill, outline, radii, alpha] = *appearance.points();
        EXPECT_EQ(radii, (std::vector<float>{1,4,7}));
        EXPECT_EQ(outline.back(), black);
        EXPECT_THROW(scatter("A", x, y).points({.sizes = {1,2}}), std::invalid_argument);
        EXPECT_THROW(scatter("A", x, y).points({.opacity = {1,2,3}}), std::invalid_argument);
        EXPECT_THROW(scatter("A", x, y).size_by(series("Mass", x), 10, 3), std::invalid_argument);
        EXPECT_THROW(figure::xy().scatter("A",x,y).color_by(series("Y",y)).logcolor(), std::invalid_argument);
        EXPECT_THROW(figure::xy().logcolor().clim(0,1), std::invalid_argument);
    }
}
