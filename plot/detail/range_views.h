/** @file
 * Loop views that every supported compiler can build.
 * The plotting library builds without Astro, so enumerate() repeats core/range_views.h.
 */
#pragma once

#include <algorithm>
#include <cstddef>
#include <ranges>
#include <utility>
#include <version>

namespace plots::detail
{
/**
 * Visit each element together with its position, counted from zero.
 *
 *     for (const auto &[i, row] : enumerate(rows))
 *
 * `row` refers to the element itself, so nothing is copied and a mutable range can be changed
 * through it. The position is a std::size_t. std::views::enumerate counts with a signed type and
 * is missing from Clang 22 and Apple Clang 17.
 */
template <std::ranges::viewable_range Range> constexpr auto enumerate(Range &&range)
{
    return std::views::zip(std::views::iota(0uz), std::forward<Range>(range));
}

/**
 * The indices first, first + step, first + 2 step, ... that lie below end.
 *
 *     for (const auto i : strided_indices(offset, count, every))
 *
 * The range is empty when `first` is not below `end`, and its size() is the number of indices.
 * `step` must be positive.
 *
 * It uses std::views::stride where the standard library has it. Clang 22 and Apple Clang 17 do
 * not, so there it computes the same indices from their count.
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
} // namespace plots::detail
