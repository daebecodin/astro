/** @file
 * Loop views that every supported compiler can build.
 * The plotting library builds without Astro, so plot/detail/range_views.h repeats enumerate().
 */
#pragma once

#include <ranges>
#include <utility>

namespace astro::detail
{
/**
 * Visit each element together with its position, counted from zero.
 *
 *     for (const auto &[i, id] : enumerate(ids))
 *
 * `id` refers to the element itself, so nothing is copied and a mutable range can be changed
 * through it. Use it when a loop needs the position as well as the element.
 *
 * Two reasons to prefer it over std::views::enumerate:
 *
 * - Clang 22 and Apple Clang 17 do not have the standard view yet. This one needs only
 *   std::views::zip, so all compilers run the same code.
 * - The position is a std::size_t, like every other index here. The standard view counts with a
 *   signed type, which needs a cast wherever the position is stored.
 */
template <std::ranges::viewable_range Range> constexpr auto enumerate(Range &&range)
{
    return std::views::zip(std::views::iota(0uz), std::forward<Range>(range));
}
} // namespace astro::detail
