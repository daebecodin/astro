#pragma once

#include "math/numeric/numerical.h"
#include "math/storage/vec2_soa.h"
#include "math/storage/vec3_soa.h"

#include <concepts>
#include <ranges>
#include <stdexcept>

namespace astro::math
{
template <typename Field> using coordinate_type = typename decltype(Field::x)::value_type;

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
    if (!numeric::matching_sizes(count, size))
    {
        throw std::invalid_argument("Mass and coordinate counts must match");
    }
}

/** Assemble one vector on demand. The returned range borrows the component arrays. */
template <soa Field> constexpr auto vectors(const Field &field)
{
    using real = coordinate_type<Field>;
    const auto indices = [](std::size_t count) { return std::views::iota(std::size_t{0}, count); };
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
