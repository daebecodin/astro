#include "core/range_views.h"

#include <concepts>
#include <cstddef>
#include <gtest/gtest.h>
#include <vector>

namespace
{
using astro::detail::enumerate;

TEST(RangeViews, EnumeratePairsEachElementWithItsPosition)
{
    const std::vector<int> values{5, 6, 7};
    std::vector<std::size_t> positions;
    for (const auto &[i, value] : enumerate(values))
    {
        static_assert(std::same_as<decltype(i), const std::size_t>);
        EXPECT_EQ(&value, &values[i]);
        positions.push_back(i);
    }
    EXPECT_EQ(positions, (std::vector<std::size_t>{0, 1, 2}));
}

TEST(RangeViews, EnumerateChangesTheOriginalElements)
{
    std::vector<std::size_t> values{5, 6, 7};
    for (const auto &[i, value] : enumerate(values))
    {
        value += i;
    }
    EXPECT_EQ(values, (std::vector<std::size_t>{5, 7, 9}));
}

TEST(RangeViews, EnumerateSkipsEmptyRangesAndOwnsTemporaries)
{
    EXPECT_TRUE(enumerate(std::vector<int>{}).empty());
    int sum = 0;
    for (const auto &[i, value] : enumerate(std::vector{1, 2, 3}))
    {
        sum += static_cast<int>(i) * value;
    }
    EXPECT_EQ(sum, 8);
}
} // namespace
