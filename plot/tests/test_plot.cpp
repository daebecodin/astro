#include "plot.h"
#include <gtest/gtest.h>

namespace
{
    using plots::figure;
    using plots::pane;
    constexpr double t[]{-2, -1, 2};
    constexpr double x[]{1, 2, 3};
    constexpr double y[]{2, 4, 8};

    template<typename Builder, typename... Args>
    concept accepts_line = requires(Builder fig, Args... args) {
        { fig.title("Test").line(args...) } -> std::same_as<Builder&>;
    };

    using flat = decltype(figure::d2());
    using spatial = decltype(figure::d3());
    using plots::samples;
    static_assert(accepts_line<flat, const char*, samples, samples>);
    static_assert(!accepts_line<flat, const char*, samples, samples, samples>);
    static_assert(accepts_line<spatial, const char*, samples, samples, samples>);
    static_assert(!accepts_line<spatial, const char*, samples, samples>);
    static_assert(accepts_line<flat, plots::series, plots::series>);
    static_assert(!accepts_line<flat, plots::series, plots::series, plots::series>);
    static_assert(accepts_line<spatial, plots::series, plots::series, plots::series>);
    static_assert(!accepts_line<spatial, plots::series, plots::series>);

    TEST(Figure, OwnsSamplesAndSharesImmutableLines)
    {
        double data[]{3, 2, 1};
        auto a = figure::d2().line("a", t, data);
        data[0] = 4;
        auto b = a;
        b.line("b", t, y);
        EXPECT_EQ(a.lines().size(), 1u);
        EXPECT_EQ(b.lines().size(), 2u);
        EXPECT_EQ(a.lines()[0], b.lines()[0]);
        EXPECT_EQ(a.lines()[0]->y.front(), 3);
    }

    TEST(Figure, RejectsInvalidSeries)
    {
        const double one[]{0};
        EXPECT_THROW(figure::d3().line("a", x, y, one), std::invalid_argument);
        EXPECT_THROW(figure::d2().line("a", x, one), std::invalid_argument);
        EXPECT_THROW(figure::d2().line("a", {}, {}), std::invalid_argument);
        EXPECT_THROW(figure::d2().line("a", x, y).line("a", x, y), std::invalid_argument);
    }

    TEST(Figure, IrregularPlaybackAndFocus)
    {
        auto fig = figure::d3().line("a", t, x, y).line("b", x, t, y).animate(t, 5).focus("b", 1);
        EXPECT_EQ(fig.focus()->index, 1u);
        EXPECT_EQ(fig.visible(0), 1u);
        EXPECT_EQ(fig.visible(.24), 1u);
        EXPECT_EQ(fig.visible(.25), 2u);
        EXPECT_EQ(fig.visible(.99), 2u);
        EXPECT_EQ(fig.visible(1), 3u);
        EXPECT_EQ(fig.visible(2), 3u);
    }

    TEST(Figure, ValidatesPlaybackAndFocus)
    {
        const double repeated[]{1, 1, 2}, two[]{1, 2};
        auto fig = figure::d2().line("a", x, y);
        EXPECT_THROW(fig.focus("b", 1), std::invalid_argument);
        EXPECT_THROW(fig.focus("a", 0), std::invalid_argument);
        EXPECT_THROW(fig.animate(repeated), std::invalid_argument);
        EXPECT_THROW(fig.animate(two), std::invalid_argument);
        EXPECT_THROW(fig.animate(t, 0), std::invalid_argument);
        fig.animate(t);
        EXPECT_THROW(fig.line("b", two, two), std::invalid_argument);
    }

    TEST(Pane, RowMajorMixedGrid)
    {
        auto a = figure::d2().line("a", x, y);
        auto b = figure::d3().line("b", x, y, t);
        auto grid = pane::grid(1, 2, {a, b});
        EXPECT_EQ(grid.rows(), 1u);
        EXPECT_EQ(grid.columns(), 2u);
        EXPECT_FALSE(grid.figures()[0].spatial());
        EXPECT_TRUE(grid.figures()[1].spatial());
        EXPECT_THROW(pane::grid(2, 2, {a, b}), std::invalid_argument);
        EXPECT_THROW(pane::grid(0, 0, {}), std::invalid_argument);
        EXPECT_THROW(pane::grid(1, 1, {figure::d2()}), std::invalid_argument);
    }
}
