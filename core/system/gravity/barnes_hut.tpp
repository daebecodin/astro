#pragma once

#include "barnes_hut.h"
#include "direct_gravity.h"
#include "math/throw_if.h"

#include <algorithm>
#include <numeric>
#include <ranges>

namespace astro::nbody
{
/** Bound massive sources only. A tracer may lie outside the root. */
template <math::floating_point real> auto barnes_hut<real>::root_cube(const stage_view &stage) const -> cube
{
    cube root{};
    const auto midpoint = [&](const auto &axis) {
        const auto coordinate = [&](std::size_t i) { return axis[i]; };
        const auto [lo, hi] = std::ranges::minmax_element(indices_, {}, coordinate);
        const calc lower = axis[*lo], upper = axis[*hi];
        const calc center = std::midpoint(lower, upper);
        root.half_width = std::max({root.half_width, center - lower, upper - center});
        return center;
    };
    const auto &[x, y, z] = stage.positions;
    root.center = {midpoint(x), midpoint(y), midpoint(z)};
    return root;
}

/** Counting sort into eight contiguous ranges without moving particle data. */
template <math::floating_point real>
auto barnes_hut<real>::partition(const stage_view &stage, indices_view sources, point_type center) -> octants
{
    octants counts{}, next{};
    const auto octant = [&](std::size_t i) { return math::octree::octant(stage.point(i), center); };
    for (auto i : sources)
    {
        ++counts[octant(i)];
    }
    std::exclusive_scan(counts.begin(), counts.end(), next.begin(), 0uz);
    for (auto i : sources)
    {
        scratch_[next[octant(i)]++] = i;
    }
    std::copy_n(scratch_.begin(), sources.size(), sources.begin());
    return counts;
}

/** Keep the node local while recursive calls can reallocate the node vector. */
template <math::floating_point real>
std::size_t barnes_hut<real>::build(const stage_view &stage, cube bounds, indices_view sources, std::size_t depth)
{
    const auto index = nodes_.size();
    nodes_.emplace_back();
    node_type node{};
    node.bounds = bounds;
    const auto &[center, half_width] = bounds;
    const bool leaf = sources.size() <= leaf_capacity || depth == max_depth || numeric::zero(half_width / 2);
    if (leaf)
    {
        node.begin = static_cast<std::size_t>(sources.data() - indices_.data());
        node.count = sources.size();
        for (auto i : sources)
        {
            node.source = combine(node.source, stage.source(i));
        }
    }
    else
    {
        const auto counts = partition(stage, sources, center);
        for (std::size_t k = 0; k < counts.size(); ++k)
        {
            if (!counts[k])
            {
                continue;
            }
            const auto cube = math::octree::child(bounds, k);
            const auto child = build(stage, cube, sources.first(counts[k]), depth + 1);
            node.children[k] = child;
            node.source = combine(node.source, nodes_[child].source);
            sources = sources.subspan(counts[k]);
        }
    }
    nodes_[index] = node;
    return index;
}

/** Leaves and accepted cells use the same softened force as direct gravity. */
template <math::floating_point real>
void barnes_hut<real>::stage_view::add(point_type &result, point_type target, monopole source) const
{
    const auto &[mass, center] = source;
    const auto &[sx, sy, sz] = center;
    const auto &[tx, ty, tz] = target;
    auto &[ax, ay, az] = result;
    const calc dx = sx - tx, dy = sy - ty, dz = sz - tz;
    const calc scale = detail::pair_scale(dx, dy, dz, G, eps2) * mass;
    ax += scale * dx;
    ay += scale * dy;
    az += scale * dz;
}

/** Follow the target's octant on split planes so its own mass is never approximated. */
template <math::floating_point real>
void barnes_hut<real>::walk(const stage_view &stage, const node_type &node, const target_type &target, bool inside,
                            point_type &result) const
{
    const auto &[bounds, source, children, begin, count] = node;
    const auto &[center, half_width] = bounds;
    const auto &[point, place] = target;
    if (count)
    {
        /* Keep the sum in registers. Clang 23 stores it after every body when it is behind a reference. */
        point_type sum = result;
        for (std::size_t k = begin; k < begin + count; ++k)
        {
            if (k != place)
            {
                stage.add(sum, point, sources_[k]);
            }
        }
        result = sum;
        return;
    }

    const auto distance = math::vec::distance(point, source.center);
    if (math::barnes_hut::can_approximate(half_width, distance, stage.theta, inside))
    {
        stage.add(result, point, source);
        return;
    }

    const auto path = math::octree::octant(point, center);
    for (std::size_t k = 0; k < children.size(); ++k)
    {
        if (const auto child = children[k])
        {
            walk(stage, nodes_[child], target, inside && k == path, result);
        }
    }
}

/** Sum in the wider pair precision and round once. */
template <math::floating_point real>
vec3<real> barnes_hut<real>::acceleration_at(const stage_view &stage, const target_type &target, bool inside) const
{
    point_type sum{};
    walk(stage, nodes_.front(), target, inside, sum);
    const auto &[ax, ay, az] = sum;
    return {static_cast<real>(ax), static_cast<real>(ay), static_cast<real>(az)};
}

/**
 * Evaluate the sources in tree order, then the tracers.
 *
 * Sources that follow each other in the tree visit almost the same cells, so most of what they read
 * is still in the cache. Neither the order nor the number of threads changes a result, because every
 * body has its own sum.
 */
template <math::floating_point real>
void barnes_hut<real>::accelerate(const stage_view &stage, const cube &root, vec3_soa<real> &acceleration,
                                  const astro::detail::thread_pool &threads) const
{
    threads.for_chunks(sources_.size(), chunk_bodies, [&](std::size_t begin, std::size_t end) {
        for (std::size_t k = begin; k < end; ++k)
        {
            /* The root encloses every source, so each one starts inside it. */
            acceleration.set(indices_[k], acceleration_at(stage, {.point = sources_[k].center, .place = k}, true));
        }
    });
    threads.for_chunks(stage.masses.size(), chunk_bodies, [&](std::size_t begin, std::size_t end) {
        for (std::size_t i = begin; i < end; ++i)
        {
            if (!numeric::positive(stage.masses[i]))
            {
                const auto point = stage.point(i);
                acceleration.set(i, acceleration_at(stage, {.point = point}, math::octree::contains(root, point)));
            }
        }
    });
}

template <math::floating_point real>
void barnes_hut<real>::operator()(const vec3_soa<real> &positions, std::span<const real> masses,
                                  vec3_soa<real> &acceleration, calc G, real softening, real opening_angle,
                                  const astro::detail::thread_pool &threads)
{
    detail::check_storage(positions, masses, acceleration);
    const auto eps2 = detail::checked_softening_squared(G, softening);
    detail::check_sources(positions, masses);
    throw_if(!numeric::nonnegative_finite(opening_angle), "Opening angle must be finite and nonnegative");

    nodes_.clear();
    indices_.clear();
    indices_.reserve(masses.size());
    for (std::size_t i = 0; i < masses.size(); ++i)
    {
        if (numeric::positive(masses[i]))
        {
            indices_.push_back(i);
        }
    }
    if (indices_.empty())
    {
        return detail::clear_acceleration(acceleration);
    }

    const stage_view stage{positions, masses, G, eps2, opening_angle};
    const auto root = root_cube(stage);
    scratch_.resize(indices_.size());
    build(stage, root, indices_, 0);
    sources_.assign_range(indices_ | std::views::transform([&](std::size_t i) { return stage.source(i); }));
    accelerate(stage, root, acceleration, threads);
}
} // namespace astro::nbody
