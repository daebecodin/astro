/** @file
 * Loop views that every supported compiler can build. Needs only the standard library.
 */
#pragma once

#include <algorithm>
#include <cstddef>
#include <ranges>
#include <utility>
#include <version>

namespace common
{
/**
 * Visit each element together with its position, counted from zero. Elements are references, so nothing is copied.
 * Use this instead of std::views::enumerate: Clang 22 and Apple Clang 17 do not have that one, and its positions are
 * signed, while every other index here is a std::size_t.
 */
template <std::ranges::viewable_range Range> constexpr auto enumerate(Range &&range)
{
    return std::views::zip(std::views::iota(0uz), std::forward<Range>(range));
}

/**
 * The indices first, first + step, first + 2 step, ... below `end`, with their number as size(). `step` must be
 * positive. The range is empty when `first` is not below `end`. Clang 22 and Apple Clang 17 have no std::views::stride,
 * so there the same indices are computed from their count.
 */
constexpr auto strided_indices(std::size_t first, std::size_t end, std::size_t step)
{
    /* iota() requires ordered bounds, but a marker offset may lie beyond the last sample. */
    const auto start = std::min(first, end);
#if defined(__cpp_lib_ranges_stride)
    const auto indices = std::views::iota(start, end);
    return indices | std::views::stride(static_cast<std::ranges::range_difference_t<decltype(indices)>>(step));
#else
    const auto remaining = end - start;
    /* Round up without adding to `remaining`, which could overflow. */
    const auto count = remaining / step + (remaining % step != 0);
    return std::views::iota(0uz, count) | std::views::transform([=](std::size_t k) { return start + k * step; });
#endif
}
} // namespace common
