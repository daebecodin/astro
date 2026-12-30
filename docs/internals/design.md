# Design

How astro is built inside. You do not need this page to use the library.

## Source organization

`astro.h` remains the application entry point. Physical quantities, reference systems and the
basic vector and number headers come from the package
[astro-units](https://daebecodin.github.io/astro-units/), which knows nothing about the
simulation code. Their include paths still start with `units/`, `math/` and `common/`. The
`math/` folder here adds error norms, storage, statistics and spatial operations. Never add a
header with the same path as one in the package. Only `units/quantity/format.h` includes
`<format>`, so `astro.h` leaves it out and `io.h` includes it. Equations and their typed
wrappers live together in `core/physics/`. Particle initialization, system construction,
integrators, recording, analysis and presets are separate modules under `core/`. Reports and
optional files live in `io/` and solver comparisons in `benchmark/`. The figures come from the package
[astro-plot](https://daebecodin.github.io/astro-plot/), and `core/adapters/` connects them to recordings. Small helpers that
use only the standard library are in `common/`. [core/settings.h](https://github.com/daebecodin/astro/blob/main/core/settings.h) lists the
numerical settings shared by several modules, such as rounding allowances and recording batch
sizes. They are `inline constexpr`, so the whole program shares one definition of each. A constant that only
one component uses stays beside that component, and physical constants are in `units/constants.h`.

## Integrator classes

**Source snapshot · Phase 2.4**  
Arrows point from public base classes to derived classes. Grouped boxes list sibling classes.

```mermaid
flowchart TD
    B[OdeBase] --> F[OdeFixed]
    B --> A[OdeAdaptive]
    A --> E[OdeEmbedded]
    A --> G[OdeGR15]
    F --> M["OdeEuler · OdeEulerCromer<br/>OdeLeapfrog · OdeRK4<br/>OdeAdamsBashforth · OdeWHFast"]
    E --> N["OdeRKF45 · OdeRKF78<br/>OdeDoPri54 · OdeVern65<br/>OdeVern98"]
```

- [OdeBase](https://github.com/daebecodin/astro/blob/main/core/ode/base/ode_base.h) owns the current [State](https://github.com/daebecodin/astro/blob/main/core/ode/base/ode_state.h), time, timestep and counters. `derivative` holds velocities and accelerations.
- A solve throws instead of returning a NaN or infinite position or velocity. The base checks the initial state before the first step, the state after every 100 steps and the state that each solve returns, and throws `std::runtime_error`. Adaptive methods reject the failing step first, with `std::domain_error`. `set_icheck()` changes or disables only the check every 100 steps. If separate `step()` calls break the state, the next solve reports it, at the latest when it ends.
- [OdeAdaptive](https://github.com/daebecodin/astro/blob/main/core/ode/base/ode_adaptive.h) owns timestep bounds, tolerances and retry limits. The [coefficient headers](https://github.com/daebecodin/astro/tree/main/core/ode/util/coefficients) contain the immutable method tables. Each solver owns its working storage.
- `ode_euler`, `ode_euler_cromer` and `ode_leapfrog` privately inherit `ode_rk`. `ode_rk4` and all five embedded methods privately inherit both `ode_rk` and `ode_erk`.
- The base supports initialization and validation. Each method fixes its stage count internally. [OdeRK](https://github.com/daebecodin/astro/blob/main/core/ode/util/ode_rk.h) reuses one derivative buffer per stage and resizes it when the particle count changes. `combine` in [ode_state.h](https://github.com/daebecodin/astro/blob/main/core/ode/base/ode_state.h) builds each stage in one pass over the particles. The embedded methods pass every row of their table as a template argument, so zero weights take no time. Forward Euler and Euler–Cromer each evaluate the derivatives once per step. Forward Euler advances position with the initial velocity. Euler–Cromer uses the updated velocity.
- [Leapfrog](https://github.com/daebecodin/astro/blob/main/core/ode/fixed/ode_leapfrog.h) uses two acceleration evaluations and one derivative buffer. It applies a half kick, a full drift and a second half kick to a trial state. The solver swaps in that state only after both evaluations succeed. Use this method for accelerations independent of velocity.

## Solver callbacks

The recorder uses `solver.solve(system, duration, accepted)` and `solver.solve_steps(system, count, accepted)`. Both call `accepted()` after the solver commits each step. Rejected attempts and zero-step runs produce no calls. Fixed solvers also accept a fourth argument for the endpoint policy, as in `solver.solve(system, duration, accepted, endpoint::exact)`.

## Custom storage

A destination satisfies `recording_storage<Storage, real>` by providing `void append(real time, const ode::state<real>& state)`. Consume or copy the borrowed data before returning. Read velocities only when requested. A destination can provide `initialize(ids, velocities)` to receive the ordered particle IDs and velocity flag before the first frame, even for a zero-step call. Copy the IDs if the destination retains them. Continuing the same recording skips initialization. Before advancing the solver, the recorder checks `is_open()`, `ids()` and `has_velocities()` when the destination exposes them. A closed, failed or moved-from HDF5 writer reports `false` from `is_open()` even when no sample is due. Destinations may implement `set_metadata(const run_metadata<real>&)` to receive a summary after each successful call.

If stepping or final sampling throws, the simulation also attempts to publish the counts and samples collected up to that point. It skips any further sampling and rethrows the original exception. For deferred HDF5 output, call `flush()` or `close()` after catching the exception to publish the partial recording. When the recorder publishes this partial summary, it marks the recording as interrupted.
The optional `/statistics` attribute `interrupted` stays true across later segments.
Older files without this attribute default to false. An abrupt process exit may prevent
the summary from being written, so a false value cannot establish that a run finished.

The all-particle path forwards the live state. For selected particles the recorder resolves IDs once and reuses a buffer. Standalone callers can use `initialize(system)`, `initial(...)`, `sample(...)` after each accepted step and `final(...)` at the endpoint. The optional `astro_hdf5` target links HighFive and its HDF5 backend.

## Math modules

Arrows point from a building block to selected headers that use it.

```mermaid
flowchart TD
    C["concepts.h<br/>Real · Arithmetic"] --> V["vec2.h · vec3.h<br/>Vec2 · Vec3"]
    C --> S2["vec2_soa.h<br/>Vec2SoA"]
    V --> N["numerical.h<br/>Validation and numerical methods"]
    N --> A["vec.h<br/>Vector algebra"]
    N --> D["distribution.h<br/>Sampling and statistics"]
    N --> S3["vec3_soa.h<br/>Vec3SoA"]
    S3 --> O["core/ode/base/ode_state.h<br/>State · Derivative"]
    A --> P["grav.h · mechanics.h<br/>Gravity, energy and momentum"]
    A --> K["orbit.h<br/>Keplerian orbital elements"]
    A --> U["kepler.h<br/>Two-body propagation"]
    S3 --> J["jacobi.h<br/>Jacobi coordinates"]
    A --> E["error.h<br/>Absolute and scaled errors"]
```

[Vec3SoA](https://github.com/daebecodin/astro/blob/main/math/storage/vec3_soa.h) stores each coordinate in a separate resizable array. The solver uses it for positions, velocities and their derivatives. Exchange two of them, or two states, with `std::ranges::swap`, which needs no temporary. [Vec2SoA](https://github.com/daebecodin/astro/blob/main/math/storage/vec2_soa.h) currently holds exactly three 2D vectors.

The solver classes live in [ode/](https://github.com/daebecodin/astro/blob/main/core/ode/ode.h).

- [vec.h](https://github.com/daebecodin/astro-units/blob/main/include/math/vector/vec.h) provides `add_scaled(start, direction, scale)` and
  `weighted_sum(a, p, b, q)`. Each component stays one fused expression.
- Measure recorded vectors with `vec::detail::nan_safe_magnitude(v)`, which keeps a NaN visible.
  Solvers use the faster `vec::magnitude(v)`, because they check every coordinate themselves.
- [coordinates.h](https://github.com/daebecodin/astro/blob/main/math/vector/coordinates.h) provides the concepts `soa` and `vector_of<real>`.
  When a function has the same body for `vec2` and `vec3`, write it once with the template parameter
  `vector_of<real> Vector`. Keep two overloads when the bodies name the components.
- [numerical.h](https://github.com/daebecodin/astro-units/blob/main/include/math/numeric/numerical.h) provides `roundoff(count)` and
  `relative_roundoff(a, b, count)` for tolerances in multiples of machine epsilon.
- [distribution.h](https://github.com/daebecodin/astro/blob/main/math/statistics/distribution.h) provides `quantile` and `quantiles`,
  which interpolate between sorted values. `quartile<double>::ranks` names the three quartiles.
- [conservation.h](https://github.com/daebecodin/astro/blob/main/core/analysis/system/conservation.h) provides
  `analysis::relative_change(value, initial)`, the signed $(E-E_0)/|E_0|$. It is empty when
  the initial value is zero.
