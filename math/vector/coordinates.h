#pragma once

#include "math/numeric/numerical.h"
#include "math/storage/vec2_soa.h"
#include "math/storage/vec3_soa.h"
#include "math/throw_if.h"

#include <concepts>
#include <ranges>

namespace astro::math
{
template <typename Field> using coordinate_type = typename decltype(Field::x)::value_type;

/**
 * A vec2 or vec3 whose coordinates have the type `real`.
 *
 * With `vector_of<real> Vector` as a template parameter, one function serves both sizes. The compiler
 * takes Vector from the argument and then checks vector_of<Vector, real>.
 */
template <typename V, typename real>
concept vector_of = std::same_as<V, vec2<real>> || std::same_as<V, vec3<real>>;

/** Live fields and borrowed frames share the same component access. */
template <typename Field>
concept soa = floating_point<coordinate_type<Field>> && (std::same_as<Field, vec2_soa<coordinate_type<Field>>> ||
                                                         std::same_as<Field, vec3_soa<coordinate_type<Field>>> ||
                                                         std::same_as<Field, vec3_soa_view<coordinate_type<Field>>>);

namespace detail
{
/** Check every component once before accessing it by particle index. */
constexpr void check_size(std::size_t count, std::size_t size)
{
    throw_if(!numeric::matching_sizes(count, size), "Mass and coordinate counts must match");
}

/** Assemble one vector on demand. The returned range borrows the component arrays. */
template <soa Field> constexpr auto vectors(const Field &field)
{
    using real = coordinate_type<Field>;
    const auto indices = [](std::size_t count) { return std::views::iota(0uz, count); };
    if constexpr (requires { field.z; })
    {
        const auto &[x, y, z] = field;
        check_size(x.size(), y.size());
        check_size(x.size(), z.size());
        return indices(x.size()) | std::views::transform([&x, &y, &z](std::size_t i) {
                   return vec3<real>{x[i], y[i], z[i]};
               });
    }
    else
    {
        const auto &[x, y] = field;
        check_size(x.size(), y.size());
        return indices(x.size()) | std::views::transform([&x, &y](std::size_t i) {
                   return vec2<real>{x[i], y[i]};
               });
    }
}
} // namespace detail
} // namespace astro::math
