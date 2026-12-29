# Gravity solvers

```cpp
auto system = make_system(bodies, {.softening = au(0.001), .gravity = gravity_solver::barnes_hut});
auto sim = make_sim(system, fixed::leapfrog(days(1)));
```

| Setting | Default | Meaning |
|---|---|---|
| `.softening` | 0 | The length $\varepsilon$ that keeps close encounters finite |
| `.gravity` | `direct` | `direct` is exact, `barnes_hut` is faster for many bodies |
| `.opening_angle` | 0.5 | The accuracy of Barnes–Hut. Smaller is slower and more accurate |
| `.shift_to_barycentric_frame` | `false` | Move the center of mass to the origin at the start |

## The force law

Each body feels the pull of all others:

$$
\mathbf a_i = \sum_{j \ne i} \frac{G m_j\,(\mathbf r_j - \mathbf r_i)}{\left(|\mathbf r_j - \mathbf r_i|^2 + \varepsilon^2\right)^{3/2}}
$$

The potential energy uses the same softened distance:

$$
U = -G \sum_{i<j} \frac{m_i m_j}{\sqrt{|\mathbf r_j - \mathbf r_i|^2 + \varepsilon^2}}
$$

Use no softening for planets and binaries, where the exact force matters. Use some for clusters, where each body stands for
many stars and close encounters are not real.

## How the forces are calculated

The default `gravity_solver::direct` has three ways to add up the pairs:

| Bodies | Without softening | Softening, one thread | Softening, several threads |
|---|---|---|---|
| 2 to 7 | pairs | pairs | pairs |
| 8 to 31 | pairs | SIMD rows | SIMD rows |
| 32 and more | blocks | SIMD rows | blocks |

- **Pairs** are visited one at a time and update both bodies.
- **Blocks** compute the whole acceleration of 32 bodies at a time, with one body per SIMD lane.
  They evaluate each pair twice, once for either body, and are still faster. Every body adds its
  terms in index order, so blocks and pairs agree in every bit.
- **SIMD rows** evaluate several pairs of one body at once. This changes the order of its sum, and
  `float` rounds that sum once instead of once per pair, so the last bits differ from the other
  two. Adaptive solvers can then choose different steps.

Coincident bodies without softening throw `std::domain_error`. Pairs check every separation. Blocks
check each finished sum, because such a pair makes it NaN.

`gravity_solver::barnes_hut` evaluates each target independently. The approximation can
produce a net force on an isolated system, so check momentum drift for long integrations.

Each simulation owns a reusable [tree](https://github.com/daebecodin/astro/blob/main/core/system/gravity/barnes_hut.h). Every force evaluation rebuilds
it from the current stage, including trial stages that the integrator may reject. Standalone
callers can reuse a tree or call `nbody::barnes_hut_acceleration` for a single evaluation.
Use separate workspaces for concurrent evaluations.

`simulation::set_threads(count)` shares the blocks of direct gravity, or the targets of the tree,
between [threads](https://github.com/daebecodin/astro/blob/main/core/thread_pool.h). The calling thread takes part and always builds the tree.
No thread writes to the bodies of another one, so the number of threads changes no result. The only
exception is direct gravity with softening, because a single thread uses SIMD rows.

Each simulation owns its threads, and a copy starts its own. They sleep between evaluations and are
only woken when there is enough work, so small systems lose nothing. On a computer that is busy with
other programs, threads can make systems of fewer than about 200 bodies slower.

The tree partitions positive-mass particle indices into eight octants. A scratch buffer
keeps the original particle order intact. Zero-mass tracers receive accelerations and
contribute no mass. Subdivision stops at eight sources, depth 64 or a vanishing child width.
The depth limit can leave larger groups in a leaf. Leaves sum individual sources and skip
self-interactions. Coincident massive sources require positive softening.

After the build, the mass and position of every source are copied in tree order, so the sources
of a leaf are neighbours in memory. The sources also receive their accelerations in that order.
This makes the walk about twice as fast and changes no result.

An internal cell of width $s$ at distance $d$ from its center of mass to the target is
approximated by a single point mass when $s/d < \theta$ and the target lies outside the cell.
The opening test uses geometric distance. Direct interactions and accepted cells use the
same softened force law. See [octree geometry](https://github.com/daebecodin/astro/blob/main/math/spatial/octree.h) and
[mass aggregation](https://github.com/daebecodin/astro/blob/main/core/physics/gravity/monopole.h).
