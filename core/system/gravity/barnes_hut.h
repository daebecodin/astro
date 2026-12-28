#pragma once

#include "core/physics/gravity/grav.h"
#include "core/physics/gravity/monopole.h"
#include "core/settings.h"
#include "core/thread_pool.h"
#include "math/spatial/octree.h"
#include "math/storage/vec3_soa.h"

#include <array>
#include <cstddef>
#include <limits>
#include <span>
#include <type_traits>
#include <vector>

namespace astro::nbody
{
/** Rebuild from each stage's positions while retaining the work buffers. */
template <math::floating_point real = double> class barnes_hut
{
    using calc = math::grav::constant_type<real>;
    using cube = math::octree::cube<calc>;
    using monopole = math::barnes_hut::monopole<calc>;
    using point_type = vec3<calc>;
    using indices_view = std::span<std::size_t>;
    using octants = std::array<std::size_t, math::octree::octant_count>;

    static constexpr std::size_t leaf_capacity = 8;
    static constexpr std::size_t max_depth = 64;
    /** Bodies per chunk of work. One thread takes neighbours in the tree, because they need about the same cells. */
    static constexpr std::size_t chunk_bodies = 16;
    /** The place of a tracer, which is never one of the sources. */
    static constexpr std::size_t not_a_source = std::numeric_limits<std::size_t>::max();

    /** Index zero is the root and can never be a child. Only leaves have a count. */
    struct node_type
    {
        cube bounds;
        monopole source;
        octants children{};
        std::size_t begin{}, count{};
    };

    /** The body whose force is summed. Its place in sources_ lets it skip itself. */
    struct target_type
    {
        point_type point;
        std::size_t place = not_a_source;
    };

    /** Borrow inputs only for the duration of a single force evaluation. */
    struct stage_view
    {
        const vec3_soa<real> &positions;
        std::span<const real> masses;
        calc G, eps2, theta;

        point_type point(std::size_t i) const
        {
            const auto &[x, y, z] = positions;
            return {x[i], y[i], z[i]};
        }

        monopole source(std::size_t i) const
        {
            return {masses[i], point(i)};
        }

        void add(point_type &result, point_type target, monopole source) const;
    };

    std::vector<node_type> nodes_;
    std::vector<std::size_t> indices_, scratch_;
    /* Mass and position in the order of indices_. The bodies of a leaf are then neighbours in memory. */
    std::vector<monopole> sources_;

    cube root_cube(const stage_view &stage) const;
    octants partition(const stage_view &stage, indices_view sources, point_type center);
    std::size_t build(const stage_view &stage, cube bounds, indices_view sources, std::size_t depth);
    void walk(const stage_view &stage, const node_type &node, const target_type &target, bool inside,
              point_type &result) const;
    vec3<real> acceleration_at(const stage_view &stage, const target_type &target, bool inside) const;
    void accelerate(const stage_view &stage, const cube &root, vec3_soa<real> &acceleration,
                    const astro::detail::thread_pool &threads) const;

  public:
    /** Supply separate, equally sized fields. θ = 0 opens every internal node. The calling thread builds the tree. */
    void operator()(const vec3_soa<real> &positions, std::span<const real> masses, vec3_soa<real> &acceleration, calc G,
                    real softening, real opening_angle = settings::default_opening_angle<real>,
                    const astro::detail::thread_pool &threads = {});
};

/** For repeated evaluations, keep a BarnesHut instance to reuse its allocations. */
template <math::floating_point real>
void barnes_hut_acceleration(const vec3_soa<real> &positions, std::span<const std::type_identity_t<real>> masses,
                             vec3_soa<real> &acceleration, math::grav::constant_type<real> G,
                             std::type_identity_t<real> softening,
                             std::type_identity_t<real> opening_angle = settings::default_opening_angle<real>)
{
    barnes_hut<real>{}(positions, masses, acceleration, G, softening, opening_angle);
}
} // namespace astro::nbody

#include "barnes_hut.tpp"
