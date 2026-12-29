# N-body solver architecture

These decisions can evolve. Ask the project owner for approval before changing them.

## C++ programming principles

- Use C++23 and the existing namespaces. Keep public APIs small, use RAII for
  resources and make ownership, borrowing and view lifetimes explicit.
- Format C++ with clang-format's Microsoft style (`BasedOnStyle: Microsoft`).
  Use four spaces per indentation level, opening braces on their own lines,
  braces around control-flow bodies and a 120-column limit.
- Write examples using public APIs exclusively. Keep reusable calculations,
  data transformations and rendering logic in their respective library
  components. Examples should show how to set up and run a workflow.
- Use parameterless `main()`, explicit configuration and direct public API
  calls in examples. Avoid command-line parsing, exception handling and
  application infrastructure unless demonstrating those features specifically.
- Library components validate inputs and propagate meaningful exceptions.
  Consumers decide how to handle failures.
- Give each function one job. Aim for 5–8 lines of logic when practical. Prefer
  non-member, non-friend helpers when public access suffices. Keep declarations
  in `.h` files and move longer template definitions into matching `.tpp` files.
- Use a newer C++ feature, or any library feature, only where it makes the code
  easier to read and costs nothing at run time. A plain loop is right when it is
  just as clear. Measure before changing code that runs for every step, frame or
  sample.
- Build a list with `| std::ranges::to<std::vector>()` when each element comes from
  one input element. Fill a container from a whole range with `assign_range` or
  `append_range`. Keep a loop when it fills several lists or can stop early.
- Reach the members of an object in one of two ways, everywhere, including tests:
  - **Structured binding** when the code uses every part, such as
    `const auto &[x, y, z] = position;`, or when the parts have no useful names, as in
    pairs, tuples and arrays. It shows that the whole value matters.
  - **Member access** when the code uses only some fields, such as `settings.adaptive`.
    It shows which ones. Use `.` on an object, and `->` through a pointer or
    `std::optional`.

  Bind with `const auto &` to read, `auto &` to update, and by value for a small
  returned view. Two cases leave no choice. Code that handles `vec2` and `vec3` at once,
  or that needs a constant expression, cannot use a binding. Force and integrator loops
  keep the form that runs fastest.
- Implement shared plotting features once. Use a unified public API and reuse
  configuration, validation, projection and drawing across dimensions. Use
  compile-time dimension selection where practical. Keep ImPlot and ImPlot3D
  calls, flags and type conversions at the rendering boundary. Live controls
  edit session settings without modifying scientific samples.
- Give a repeated or multi-step calculation a named function. Keep a fused
  expression such as `x + scale * dx` whole inside that function, as
  [add_scaled](https://github.com/daebecodin/astro-units/blob/main/include/math/vector/vec.h) does. Splitting it across functions
  changes the rounding.
- Put constants shared by several files in [core/settings.h](../core/settings.h),
  or [plot/config/defaults.h](../plot/config/defaults.h) for plotting, as
  `inline constexpr`. Keep a constant with one user beside its code.
- Write a `std::size_t` literal as `0uz` where the type matters, such as in
  `std::views::iota(0uz, n)` or `std::max(i, 1uz)`. A declaration that already
  names the type, such as a loop counter, needs no suffix.
- When a loop needs both an element and its position, use `enumerate` from
  [common/range_views.h](../common/range_views.h). Step through every nth index
  with `strided_indices` from the same header. The standard views are missing
  from some supported compilers. Keep plain index loops in force and integrator
  kernels.
- Convert a project enum to its number with `std::to_underlying`. Third-party
  flags keep the type their library expects, such as `int` for ImPlot.
- Write one chained setter with an explicit object parameter instead of a pair
  of `&` and `&&` overloads, and finish it with
  [chain](../plot/detail/chain.h).
- Check a precondition with `throw_if(problem, "message")` from
  [common/throw_if.h](https://github.com/daebecodin/astro-units/blob/main/include/common/throw_if.h). Keep an `if` for messages built at
  runtime and inside force and integrator loops. When one failure must not stop
  the rest of the work, use `capture_failure` from
  [common/cleanup.h](../common/cleanup.h).
- Put a helper that both Astro and the plotting library use in `common/`, and
  include only the standard library there. Each library brings it into its own
  namespace with a short header, such as [math/throw_if.h](https://github.com/daebecodin/astro-units/blob/main/include/math/throw_if.h)
  or [plot/detail/cleanup.h](../plot/detail/cleanup.h). Other files include that
  short header.
- Shorten a namespace that a file repeats about five times or more with an alias.
  The aliases for Astro's namespaces are in
  [io/namespaces.h](../io/namespaces.h) and
  [plot/adapters/namespaces.h](../plot/adapters/namespaces.h). Do not add one
  directly to `astro`. Programs often write `using namespace astro`, so a new
  name there can clash with theirs or with `plots`.
- Build a third-party flag mask from a list of settings with
  [combine_flags](../plot/detail/flags.h).
- Use named predicates for validation and `constexpr` where appropriate. Check
  dimensions, numerical conversions and size narrowing before use.
- Document public interfaces with Doxygen. For scientific calculations, state
  the equation, units, assumptions and any significant order of operations.
  Keep reusable calculations independent of plotting and presentation.
- Prefer lazy views and `std::span` for borrowed ranges. Keep ownership alive
  for persistent views. Share immutable buffers when several consumers need
  the same samples. Keep metadata separate from numerical arrays.
- Write SIMD-friendly C++ from the start. Preserve structure-of-arrays storage,
  traverse contiguous ranges and keep independent loop iterations simple.
  Hoist invariant work and avoid allocations in hot loops. Respect chunk
  boundaries, strides, aliasing and floating-point accuracy.
- Keep allocation details private. Use natural alignment by default. Before
  introducing stronger alignment or explicit SIMD, profile representative
  optimized builds and inspect compiler vectorization reports. Verify alignment
  for each accessed slice before assuming it. Test tails and unaligned inputs.
- Use GoogleTest for correctness and regressions. Test the plotting library
  independently of Astro.
- Test each rule once. Before writing a test, look for one that already covers the
  rule and extend it. Run a test in both `float` and `double` only when the number
  type can change the result, as with rounding, tolerances, limits and stored files.
  [test_float.cpp](../tests/core/test_float.cpp) builds every member of the main
  classes for `float`, so the other tests need only `double`.
  Study reference implementations and implement the algorithms in project style.

## Simulation ownership

Two simulations can share one physical system while advancing independently.

```mermaid
flowchart TD
    A["Simulation A"] -->|shared ownership| S["System<br/>Masses, initial conditions, force model"]
    B["Simulation B"] -->|shared ownership| S
    A -->|owns by value| E["OdeEuler"]
    B -->|owns by value| R["OdeRK4"]
    E -->|owns| X["State A, time, counters"]
    R -->|owns| Y["State B, time, counters"]
```

Examples assume `using namespace astro;` for the public API. Each simulation holds a `std::shared_ptr<const system<real>>` and selects its integrator at compile time. The system stays alive until the last shared owner releases it. Keep any mutable aliases read-only during runs.

Each integrator starts with a copy of the initial state. The [simulation](../core/simulation/simulation.h) passes the system to the integrator for derivative evaluations. It requires no plotting backend and stores no trajectory history.

```cpp
#include "core/ode/ode.h"
#include "core/simulation/simulation.h"

/* Inside a function with a populated double-precision batch and system options. */
auto system = nbody::make_system(bodies, options);
nbody::simulation rk_run(system, ode::fixed<double>::rk4(0.01));
nbody::simulation radau_run(system, ode::adaptive<double>::gr15(0.01));
rk_run.solve(10.0, ode::endpoint::exact);
radau_run.solve(10.0);
const auto& live = radau_run.state();
```

`make_system` consumes the batch on success. Configure each solver before construction. The optional third argument to `simulation` sets the starting time, which defaults to zero. Use `step()`, `step(dt)`, or `solve_steps(count)` for step-based control. Read statistics through `solver()`. The live state changes as the simulation advances. Copy it to keep a snapshot.

`reset()` restores the initial state, time and starting timestep, clears integration counters and preserves solver settings. The `ode::adaptive` group includes all five `ode::embedded` pairs and GR15.

## Source organization

`astro.h` remains the application entry point. Physical quantities, reference systems and the
basic vector and number headers come from the package
[astro-units](https://github.com/daebecodin/astro-units), which knows nothing about the
simulation code. Their include paths still start with `units/`, `math/` and `common/`. The
`math/` folder here adds error norms, storage, statistics and spatial operations. Never add a
header with the same path as one in the package. Only `units/quantity/format.h` includes
`<format>`, so `astro.h` leaves it out and `io.h` includes it. Equations and their typed
wrappers live together in `core/physics/`. Particle initialization, system construction,
integrators, recording, analysis and presets are separate modules under `core/`. Reports and
optional CSV and HDF5 files live in `io/`, solver comparisons in `benchmark/` and the standalone
plotting library in `plot/`. Astro and the plotting library share the small helpers in
`common/`, which use only the standard library. [core/settings.h](../core/settings.h) lists the
numerical settings shared by several modules, such as rounding allowances and recording batch
sizes.

## Simulation and trajectory views

`make_sim<Solver>(bodies, dt, options)` copies an lvalue batch and consumes an
explicit rvalue. Use `options.initial_time` for a signed starting epoch and
`options.system` for gravity settings. The shared-system overload accepts the initial
time as its third argument. Reset restores the initial epoch and timestep.

`history[frame, id]` returns one particle's position and, when recorded, its velocity:
`const auto [position, velocity] = history[frame, id];`. The velocity is a `std::optional`.
Inside a macro such as `EXPECT_EQ`, wrap the subscript in parentheses, because the
preprocessor reads its comma as an argument separator.

`physical(sim)` borrows the evolving solution. `physical(history)` borrows recorded
frames. Use `has_physical_units()` or `try_physical(source)` if physical references may be
missing. Numerical access stays available for all frames. `analyze(source)` provides
physical analysis through `astro.h` or `core/analysis/analysis.h`. All three functions
borrow their argument, so passing a temporary does not compile.

Each unit, such as `days` or `au`, is one object of type
[unit_factory](https://github.com/daebecodin/astro-units/blob/main/include/units/quantity/unit_factory.h). It takes a number, a quantity to convert
or a list of either, and can be passed to an algorithm:
`std::views::transform(samples, days)`. It takes no explicit template argument, so write
`days(5.0f)` to choose the number type.

Paths, diagnostic columns, named unit conversions, `value` and `si` over ranges are lazy.
Keep the source alive and unmoved while borrowing it. Obtain a new view after replacing
the source or changing its metadata. A path keeps its original frame count. Use
`collect` for an independent vector. Frame `positions()` and `velocities()` materialize
owned arrays in recorded ID order. Each trajectory chunk stores its frames one after
another, so a particle's entry is `frame * particle_count + slot`. Chunks remain
separate allocations. The trajectory does not flatten them.

## Physical units and gravity settings

`particle_batch` carries the selected `unit_system`. Select `units::normalized(G)` for numerical
experiments or choose physical descriptors such as `units::au`, `units::solar_mass` and
`units::day`. Custom descriptor symbols must have static storage. A default batch uses SI
gravity and leaves recording labels unspecified for compatibility. Its numerical reference
scales are SI. A purely numerical batch has no physical references. A normalized batch
with physical references supports the same conversions as any other physical batch.

The units library owns scale definitions, dimension checks and numerical conversions.
Particle inputs and presets retain tagged values until insertion. A plain number uses
the destination frame. The preset catalog keeps measured JPL values separate from
nominal unit definitions. Distribution functions in `core/physics/distribution/quantity_distribution.h` accept
compatible quantities, preserve the first bound's unit and delegate sampling to
`math::stats`. Random engines remain caller-owned.

`make_system` resolves `system_options` into an immutable `system_config` before taking
particle ownership. A tagged softening length resolves in the batch frame. A numerical
softening already uses the batch length unit. The Barnes–Hut opening criterion is
dimensionless. Only the resolved configuration stores numerical G. The simulation
factory converts the initial step once. Duration overloads convert at entry, and the
recorder resolves scheduled times when a session starts. Neither the force loop nor the
interpolator performs unit conversions.

## Orbital initialization

`bodies.add(properties, orbit)` uses the default primary. The overload
`bodies.add(primary, properties, orbit)` selects a primary for that insertion only.
Both resolve a numerical or tagged semi-major axis through `astro::resolve<real>`.
For example, in SI units, `2000.0` and `kilometers(2)` give the same axis.

For bound orbits, supply `.orbital_period = days(365.25)` or a positive number
in batch time units. Purely numerical batches require a number. Single bodies, binaries,
collections and subsystems share the same conversion. Astro derives
a = ∛(μ(T / 2π)²) once during initialization. For a subsystem, μ includes its
total mass and the outer primary's mass.

With a period present, zero (the default axis) means derive the axis. A nonzero
axis must agree with the period within floating-point rounding tolerance. This
allows reusing bound elements from `cartesian_to_keplerian` with the same μ.
For hyperbolic orbits, supply a negative semi-major axis and omit the period.

In `astro::math::grav`, `gravitational_parameter(m, G)` returns Gm for one source.
The two-body overload `gravitational_parameter(M, m, G)` requires the third argument
and returns G(M + m). A massless tracer therefore uses GM. The particle helper
`detail::relative_state` computes Cartesian position and velocity relative to the primary.
The batch adds the primary's position and velocity before storing the particle.

### Binary and collection initialization

```cpp
particle_batch bodies(units::astronomical);
auto [a, b] = bodies.add_binary(
    {.name = "A", .mass = solar_masses(1)},
    {.name = "B", .mass = solar_masses(1)},
    {.semi_major_axis = au(1)});
```

The elements describe B relative to A. Each star in this circular example starts
0.5 AU from the origin. For either relative position or velocity q, the two values are
−m₂q/(m₁ + m₂) and m₁q/(m₁ + m₂). Only the new pair is centered. Existing particles
and the default primary stay unchanged.

| Call | Input |
|---|---|
| `add(states)` | Cartesian bodies in the batch frame |
| `add(group)` | Each `orbital_body` contains a body and orbit about the default primary |
| `add(primary, group)` | The same grouped inputs about a specified particle ID |
| `add(primary, properties, orbits)` | Equal-length arrays of body properties and orbital elements |

Collections accept arrays, vectors or spans and return IDs in input order. If an insertion
fails, the batch restores its particles and next ID. Reacquire borrowed views after an
insertion attempt because storage may have moved.

### Orbital subsystems

The outer orbit describes the subsystem's barycenter relative to the selected primary.
This example uses idealized circular orbits.

```cpp
particle_batch earth_system(units::astronomical, {"Earth", earth_masses(1)});
earth_system.add({"Moon", earth_masses(0.0123)}, {.semi_major_axis = kilometers(384400)});

particle_batch solar_system(units::astronomical, {"Sun", solar_masses(1)});
auto ids = solar_system.add(earth_system, {.semi_major_axis = au(1)});
```

Use `add(primary, subsystem, orbit)` to choose another destination primary by ID.
For physical batches, `unit_system::conversion_to` prepares length, mass and velocity
conversions once per insertion. Numerical batches must have identical unit systems. The source needs positive total mass and can
include tracers. It needs no default primary.

Astro subtracts the source center of mass and bulk velocity, then places the group
using μ = G(M_primary + M_subsystem). The source stays reusable. The returned IDs
belong to the destination in source storage order. Every member participates in
the same gravity calculation as the other particles. No hierarchy persists.

## Gravity evaluation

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

Each simulation owns a reusable [tree](../core/system/gravity/barnes_hut.h). Every force evaluation rebuilds
it from the current stage, including trial stages that the integrator may reject. Standalone
callers can reuse a tree or call `nbody::barnes_hut_acceleration` for a single evaluation.
Use separate workspaces for concurrent evaluations.

`simulation::set_threads(count)` shares the blocks of direct gravity, or the targets of the tree,
between [threads](../core/thread_pool.h). The calling thread takes part and always builds the tree.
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
same softened force law. See [octree geometry](../math/spatial/octree.h) and
[mass aggregation](../core/physics/gravity/monopole.h).


## Solver callbacks

The recorder uses `solver.solve(system, duration, accepted)` and `solver.solve_steps(system, count, accepted)`. Both call `accepted()` after the solver commits each step. Rejected attempts and zero-step runs produce no calls. Fixed solvers also accept a fourth argument for the endpoint policy, as in `solver.solve(system, duration, accepted, endpoint::exact)`.

## Creating and reporting a simulation

Include `astro.h` for the solver and `io.h` for optional reports. Bind numerical
settings to the integrator. `make_sim` copies an lvalue batch, moves a temporary,
or shares the immutable source from `make_system`. Each simulation has its own solver.

```cpp
using namespace astro;
auto sim = make_sim(bodies, adaptive::dopri54({.dt = years(100), .rtol = 1e-10, .atol = 1e-12}));
const io::console report{.time = units::year};
const auto history = sim.report(report).run(megayears(2), {
    .save = every(years(1'000))
});
io::print(history, 0);
```

Every setting of an integrator has a name. Fixed methods only take `.dt`, and adaptive ones also
`.rtol`, `.atol`, `.min_dt`, `.max_dt` and `.max_retries`, in this order. `.dt` is always required,
because a good step depends on the system. The step can also stand on its own, as in
`fixed::leapfrog(days(1))` or `adaptive::dopri54(days(1), {.rtol = 1e-10})`.

The example assumes a batch with physical scales. See [the figure-eight example](../examples/figure_eight.cpp).
`sim.run(duration)` is silent. `sim.report(io::console{}).run(duration)` prints
settings, throttled progress and a summary. A named reporter reuses the same settings
across simulations. The wrapper borrows the simulation and copies the reporter.
Set `.progress = false` to suppress progress. `.format` holds the number style and the
destination, as in `.format = {.precision = 4, .output = &stream}`.
`io::print` takes the same `io::format`, so one style works for every report. It accepts
batches, initial conditions, live simulations, trajectories, HDF5 files and benchmark
results. See [the headless example](../examples/simulation.cpp).

A custom reporter provides `begin(run, target)`, `update(time)` and `end(run)`. Its `begin`
can take the resolved endpoint policy as a third argument. `io::console` uses it to round
the estimated step count the way the solver will.

`sim.run(duration)` ends exactly at the requested time, so the last step of a fixed method can
be shorter. Set `{.endpoint = endpoint::fixed_step_nearest}` to take full steps only.
`sim.run_steps(count)` takes a fixed number of accepted steps instead. Adaptive methods always
end at the requested time.
`run_options::save_velocities` defaults to true. Disabling it omits velocity samples from
the recording. The integrator still evolves the full state.

## Recording trajectories

[Recorder](../core/simulation/recording/recorder.h) samples the solution after each accepted step. [Trajectory](../core/simulation/trajectory/trajectory.h) owns the saved frames independently of the simulation. Each [chunk](../core/simulation/trajectory/chunk.h) holds consecutive frames in separate coordinate arrays. A frame borrows read-only spans. Keep the trajectory alive while using a frame or path.

| Call | Use it for | A fixed method ends at |
|---|---|---|
| `sim.run(duration, options)` | One run that returns a new trajectory | The exact time |
| `sim.run_steps(count, options)` | The same for a number of steps | The last full step |
| `sim.record(duration, recorder)` | The first part of a run with your own recorder | The nearest full step |
| `sim.record(duration, recorder, storage)` | Later parts, or your own storage | The nearest full step |

`sim.record_steps()` takes a recorder in the same two ways. `record` keeps full steps by default,
because a shortened step in every part of a run hurts methods that reuse earlier steps, such as
Adams–Bashforth. Pass `endpoint::exact` as the last argument to change that.

[run_options](../core/simulation/recording/run_options.h) holds the settings for `sim.run()`,
`sim.run_steps()`, `recorder` and `io::hdf5::run()`.

| `run_options` field | Default | Behavior |
|---|---|---|
| `save` | `every_steps(1)` | When to save a frame. See the choices below |
| `units` | Empty | Explicit physical units supply labels automatically. Labels alone never rescale values |
| `particles` | Empty | All particles in system order, or selected IDs in the specified order |
| `save_velocities` | `true` | Include velocities alongside positions. Turning them off halves the space for coordinates |
| `initial` | `true` | Save the starting state once per recording |
| `final` | `true` | Save each call's endpoint if its timestamp has not already been saved |
| `diagnostics` | Off | Solver statistics. `.diagnostics = {.save_every = 5}` saves them every five accepted steps |
| `endpoint` | `exact` | Where a run with a duration stops. `recorder` and `run_steps()` have no end time and reject it |

`save` holds exactly one of these choices, so two of them cannot conflict:

| Choice | Saves a frame |
|---|---|
| `every_steps(3)` | After every third accepted step |
| `every(days(10))` | At a fixed time interval from the start. A plain number uses simulation time units |
| `at_times({days(1), years(2)})` | At the listed absolute times, in increasing order |

Zero steps, an interval that is not positive and an empty list throw `std::invalid_argument`.
[save_schedule.h](../core/simulation/recording/save_schedule.h) defines the choices.

```cpp
const auto ids = sim.system().particles().ids();
nbody::recorder<double> selected({
    .save = nbody::every_steps(3),
    .particles = {ids.back(), ids.front()}  /* Requires at least two bodies. */
});

auto history = sim.record_steps(2, selected);
sim.record_steps(4, selected, history);
auto orbit = history.path(ids.front());
```

The example records steps 0, 2, 3 and 6. Saving the first endpoint at step 2 leaves the next scheduled sample at step 3. Rejected attempts never count. Adaptive intervals can vary in physical time. Step-based frames store the actual solver time. `sim.record` with a duration keeps full steps by default and can take zero steps. Pass an endpoint as the last argument to change that, as in `sim.record(0.4, selected, endpoint::exact)`.

### Physical-time sampling

Use the same `every(...)` interval and start time for comparisons across adaptive solvers. Set `final = false` for a uniform grid. With the default `final = true`, an off-grid endpoint adds a sample at the actual end of each call. Sampling leaves solver steps and force evaluations unchanged.

```cpp
nbody::recorder<double> uniform({
    .save = nbody::every(0.25),
    .final = false,
    .units = {.length = "km", .mass = "kg", .time = "s"}
});
auto data = sim.record(10.0, uniform);
const auto& run = data.metadata().value();
const auto& settings = *run.settings;
```

The [time sampler](../core/simulation/recording/time_sampler.h) computes targets from the first time plus an integer multiple of the interval. Consecutive calls with the same destination share that grid. Advancing without recording starts a new grid on resumption. Skipped intervals produce no samples.

At a step boundary the sampler stores the accepted solution and merges roundoff-sized timestamp differences. Inside a step it uses a cubic Hermite polynomial matching position and velocity at both ends. Its derivative supplies the sampled velocity. Even position-only recording needs endpoint velocities for interpolation. The sampler retains the previous selected state and reuses a temporary output buffer.

**Accuracy limit.** Interpolated points can be less accurate than the accepted states of high-order solvers. A smaller output interval gives more samples of the same polynomial. For close encounters, reduce the integration step or adaptive maximum timestep and check convergence. Use step-based recording to inspect the solver's actual accepted states.

### Explicit recording times

Pass a nonempty, strictly increasing list of finite absolute times to `at_times`. Plain numbers and times with units can be mixed. For a `std::vector<double> values`, write `at_times({values.begin(), values.end()})`.

```cpp
nbody::recorder<double> requested({.save = nbody::at_times({0.1, 0.35, 1.0}), .initial = false, .final = false});
auto history = sim.record(0.5, requested);
sim.record(0.5, requested, history);
```

Starting at zero, the first call saves 0.1 and 0.35. The second saves 1.0. The same interpolation applies between accepted steps. Explicit times use exact comparisons so adjacent targets stay distinct. Resuming after a gap skips missed targets. The default boundary flags add the initial state and each call's endpoint unless already saved. Disabling them still keeps explicitly requested boundaries.

`history.metadata()->settings->save_times` holds the full requested list. Read frame times for the samples actually stored.

### Physical analysis

`analysis::physical` uses the same measurement and orbital calculations as `analysis`.
It restores SI quantities and radians for live systems, recorded frames and series.
Series timestamps are physical seconds. Dimensional measurements widen float magnitudes
before SI conversion to accommodate stellar energies and angular momenta.
The physical axis is optional for parabolas and the period is optional for unbound orbits.
Physical analysis requires numerical reference scales. For purely numerical systems,
manual recordings or older files without references, use `analysis` in simulation units.

### Run metadata

[RunMetadata](../core/simulation/recording/metadata.h) stores the first and last recording times, successful samples and counts of accepted steps, rejected attempts and force evaluations. Counters exclude work before recording and between recording calls. The time bounds include the endpoints even when neither endpoint is saved.

The recorder and trajectory share immutable settings. These include the method, initial timestep proposal, adaptive tolerances and limits when applicable, GR15 controller, gravity configuration, sampling options, unit labels, total particle count and recorded particle properties in column order. Physical batches record numerical length, GM and time references and their unit system mode.

Four accessors on `run_settings` borrow related fields: `solver()`, `source()`, `cadence()` and `contents()`. Use one when you need the whole group. For one or two values, name the field, as in `settings->initial_dt`.

```cpp
const auto &[name, method, dt, adaptive] = history.metadata()->settings->solver();
```

Settings, physical scales, recorded particles and gravity configurations compare exactly with `==`. `run_counts` supports `+=` to combine segments and `-` for the work between two readings of the same counters.

Display labels alone never establish physical scales. Metadata describes a run and does not contain restartable solver state or the initial conditions of omitted bodies.

After recording, use `history.metadata()` or `recorder.metadata()`. A manually populated trajectory can have no metadata. Resetting the recorder leaves existing history intact.

### Recording lifetime

- The two-argument overloads start a fresh recording at the current simulation time. They reset the recorder's cadence and sample count.
- The three-argument overloads append to caller-owned storage. Continue with the same recorder and destination. Only steps taken during recording count toward the cadence.
- Each simulation run has an internal identity. Copying or resetting a simulation starts an independent run, even when the system, solver and time match. Moving a simulation preserves its recording session.
- To switch runs, call `recorder.reset()` and supply a fresh destination, or use the two-argument overload to start a new trajectory.
- `sample_count()` counts successful writes. An output exception propagates after any already accepted step. The simulation stays at that accepted state.

### Custom storage

A destination satisfies `recording_storage<Storage, real>` by providing `void append(real time, const ode::state<real>& state)`. Consume or copy the borrowed data before returning. Read velocities only when requested. A destination can provide `initialize(ids, velocities)` to receive the ordered particle IDs and velocity flag before the first frame, even for a zero-step call. Copy the IDs if the destination retains them. Continuing the same recording skips initialization. Before advancing the solver, the recorder checks `is_open()`, `ids()` and `has_velocities()` when the destination exposes them. A closed, failed or moved-from HDF5 writer reports `false` from `is_open()` even when no sample is due. Destinations may implement `set_metadata(const run_metadata<real>&)` to receive a summary after each successful call.

If stepping or final sampling throws, the simulation also attempts to publish the counts and samples collected up to that point. It skips any further sampling and rethrows the original exception. For deferred HDF5 output, call `flush()` or `close()` after catching the exception to publish the partial recording. When the recorder publishes this partial summary, it marks the recording as interrupted.
The optional `/statistics` attribute `interrupted` stays true across later segments.
Older files without this attribute default to false. An abrupt process exit may prevent
the summary from being written, so a false value cannot establish that a run finished.

The all-particle path forwards the live state. For selected particles the recorder resolves IDs once and reuses a buffer. Standalone callers can use `initialize(system)`, `initial(...)`, `sample(...)` after each accepted step and `final(...)` at the endpoint. The optional `astro_hdf5` target links HighFive and its HDF5 backend.

### HDF5 output

[HDF5Writer](../io/hdf5/hdf5_writer.h) creates one file per recording. It accepts the same ordered selection and optional velocities as `trajectory`. Both use [Chunk::capacity](../core/simulation/trajectory/chunk.h) to target 8 MiB per buffer, capped at 4,096 frames. A larger single frame occupies its own buffer. The writer copies borrowed coordinates before returning from `append()` and reuses the buffer after writing each batch. When exporting an existing trajectory, `write(history)` writes its chunks directly without allocating a second frame buffer. Storage backends use the internal `nbody::detail::trajectory_access` helper to borrow or transfer chunks. Application code uses the frame, path and sample APIs.

The reader and writer share [schema paths and dataset handles](../io/hdf5/hdf5_schema.h). The root attribute `schema_version` is 1. Dataset dimensions below use F for saved frames and N for selected particles. Times and coordinates retain the simulation scalar type.

| Path | Contents |
|---|---|
| `/particles/id` | N unsigned 64-bit IDs in column order |
| `/trajectory/time` | F strictly increasing simulation times |
| `/trajectory/position/{x,y,z}` | Three F × N coordinate arrays |
| `/trajectory/velocity/{x,y,z}` | Three F × N arrays when velocities are enabled |
| `/diagnostics` | Optional group with accepted-step interval attribute `save_every` |
| `/diagnostics/time` | D accepted-step endpoints, independent of frame count F |
| `/diagnostics/timestep` | D accepted step sizes when selected |
| `/diagnostics/{evaluations,rejections}` | D cumulative unsigned 64-bit counts per selected column |
| `/particles/{name,mass,radius}` | Selected particle properties in column order |
| `/solver`, `/gravity`, `/units` | Attributes for the method, initial timestep, adaptive settings, gravity, labels and optional physical references |
| `/recording` | Sampling attributes and optional `save_times` dataset |
| `/statistics` | Start and end times, samples, accepted steps, rejections and evaluations |

The `/gravity` attributes `solver` and `opening_angle` record the force method and its
configured angle. Legacy schema 1 recordings without either attribute use direct gravity.
A file containing only one of the two attributes is incomplete.

Diagnostic samples use an independent buffer of 4,096 rows. A run shorter than its
diagnostic interval still creates the selected columns with zero rows. Export writes
existing diagnostic vectors directly. A manual trajectory retains its first successful
diagnostic append's interval and column selection for export. Subsequent appends
must use the same settings. Clearing a streaming buffer retains its allocated capacity.

With run statistics, the expected row count is `accepted / save_every` using integer
division. An interrupted recording can contain fewer rows if sampling failed after
an accepted step. Extra rows are always invalid. Manual files without statistics
skip this comparison. Counters may stay constant but cannot decrease across batches.

Physical recordings add four scalar attributes to `/units`. The `meters`, `gm` and
`seconds` attributes give the SI reference values. The `mode` flag is zero for physical
units and one for normalized physical units. The reader accepts older files without
these attributes and rejects partial reference sets.

Manual trajectories without run metadata store only IDs and trajectory datasets. With the default `flush_on_record = true`, completing a recording call writes any partial chunk, stores settings once, updates cumulative statistics and flushes the file. Continuing with the same recorder and open writer extends the datasets. Reopening an existing file for append is unsupported. Enabling overwrite truncates the file at construction.

With `flush_on_record = false`, full chunks still extend the datasets. The writer retains the partial chunk and the latest cumulative run summary until `flush()` or `close()`, even for calls that save no frames. A flush with no pending changes does nothing. A crash can leave dataset lengths ahead of the saved statistics. A flush does not make the file an atomic snapshot or save solver restart state.

Use `flush()` for intermediate manual output and `close()` to report pending write errors. Destruction attempts a final flush but cannot propagate exceptions. After an I/O failure, treat the file as incomplete.

HDF5 1.14 crashes the program if a write fails on a full disk. The writer therefore [checks the free space](../io/disk_space.h) before it opens a file and before every write. If the data and a reserve of 16 MiB do not fit, it throws `std::filesystem::filesystem_error` with the code `std::errc::no_space_on_device`. Opening a new file needs twice that reserve. What happens to the file depends on the call:

- `file.write(data)` checks the complete size first, so nothing is written. A compressed trajectory is checked one batch at a time, and the partial file is removed.
- `file.run()` checks the reserve before it integrates and then one batch at a time. The frames written so far stay readable in the partial file, but the run settings can be missing.

In both cases an existing file stays as it was. With `overwrite`, the disk needs room for the old and the new file at the same time.

Another program can still fill the disk between a check and the write that follows it.

### HDF5 input

[HDF5Reader](../io/hdf5/hdf5_reader.h) opens a completed file read-only. Construction checks schema version 1, unique particle IDs, dataset dimensions, axis types and metadata consistency. When present, metadata must satisfy the simulation’s gravity, particle, sampling and solver constraints. Run bounds must be finite and ordered. Coordinates and timestamps are loaded on demand. Use a reader matching the file precision or read float data into doubles. Reading doubles into floats is rejected to avoid silently merging distinct timestamps.

`read()` transfers validated chunks into a trajectory without a second coordinate copy. `read(offset, count)` uses the same chunk budget for selected rows. The range overload always omits run metadata and diagnostics, even if the range covers every frame. The original counters remain available through `reader.metadata()`. Empty ranges at the end of the file are valid.

`frame(index)` returns an owning snapshot. `path(id, offset, count)` selects the time range and one position column per axis. The reader resolves stable IDs through the same sorted slot index as the in-memory trajectory. Time ordering is checked over the rows loaded by trajectory and path reads. Use a full read to check the entire time sequence.

A full read transfers diagnostic vectors into the trajectory. `diagnostics(offset, count)`
loads only the requested diagnostic rows and preserves cumulative counts. Validation
checks increasing times, positive finite timesteps and nondecreasing counters within
the selected rows. Use `diagnostics()` to validate the complete sequence without
loading particle coordinates. A missing diagnostic group disables sampling, while
an empty group with the required zero-length datasets preserves its settings.

### Concurrent output

[HighFive documents thread-safety limitations](https://highfive-devs.github.io/highfive/) even when HDF5 itself is built with thread safety. Separate file names prevent overwrites but do not guarantee safe simultaneous calls within a process.

For independent runs today, use one process per simulation with a unique output file. Open files inside the owning process. For several simulation threads in one process, keep all HighFive and HDF5 operations on one I/O thread, including creation, reads, writes, metadata updates, flushing and destruction. Never pass open handles between threads.

If asynchronous output becomes necessary, use this design:

1. Each simulation owns its recorder. Copy borrowed state into owned frame buffers before `append()` returns. Never enqueue spans into live solver or recorder memory.
2. Move completed chunks into a bounded queue tagged by run and sequence number. Block producers when full to bound memory and preserve every sample.
3. The I/O thread owns one file per run and writes chunks in order. Send final metadata after the last chunk, then flush and close. Report failures to the producer and wake blocked threads.
4. Test simultaneous runs with distinct IDs and timestamps. Compare files against serial runs and cover queue saturation, write failures and shutdown.

This is a design constraint for future I/O. Today only gravity uses several threads. Everything else, including all I/O, runs on the thread that calls it.

## HDF5 initial conditions and restarts

Link `astro_hdf5` to enable `io::hdf5` in `io.h`. Paths accept
`std::filesystem::path` and compatible strings. The library manages file handles.

`io::hdf5` stands for one file. Creating the object does not touch the disk.

| Call | What it does |
|---|---|
| `file.run(sim, {.duration = years(2)})` | Integrate straight into the file, or do nothing if it already holds this run |
| `file.write(data)` | Save particles, initial conditions or a trajectory |
| `file.read()` | Read the whole trajectory |
| `file.load()`, `file.load({.index = 5})` | Load the start or one saved frame for a restart |
| `file.load(units::si)`, `file.load(units::si, {.index = 5})` | The same in other units |
| `file.exists()` | Check for the file |
| `io::print(file)`, `io::print(file, {.index = 5})` | Print the summary or one saved frame |

```cpp
using namespace astro;
const io::hdf5 file("binary.h5");
file.run(make_sim(presets::binary(), fixed::leapfrog(.01)), {.duration = 20});
const auto reference = file.read();
io::print(file.load());
auto dp = make_sim(file.load(), adaptive::dopri54({.dt = .01, .rtol = 1e-10, .atol = 1e-12}));
const auto history = dp.run(20, {.save = every(.01)});
auto restart = make_sim(file.load({.index = 5}), fixed::leapfrog(.01));
```

`file.run` takes these named settings. Only `.duration` is required.

| Setting | Default | Meaning |
|---|---|---|
| `.duration` | | How long to integrate from the current time of `sim` |
| `.sampling` | Every accepted step, exact end | The [run options](#recording-trajectories), such as `{.save = every(days(10))}` |
| `.compression` | 0 | The gzip level, up to 9 |
| `.overwrite` | `false` | Run again and replace the file, whatever it holds |
| `.flush_on_record` | `true` | See [HDF5 output](#hdf5-output) |

It uses a copy of the simulation, so `sim` does not move, and it returns nothing. Call `file.read()`
for the trajectory. What it does depends on the file:

| The file | Without `.overwrite` |
|---|---|
| Is missing | Runs and writes the file |
| Holds the same finished run | Does nothing |
| Holds another run, an unfinished one or only particles | Throws `std::invalid_argument`, names the difference and leaves the file alone |

Two runs are the same if the number type, solver settings, particles, units, gravity, sampling, start
and end agree exactly. The end may differ by the solver's roundoff tolerance. Spaces around a name do not
count, because CSV and FITS files lose them.

The file always holds the complete start, for this check and for restarts. `file.run` therefore throws
before it integrates if the sampling leaves out velocities, the initial frame or some of the particles.
Use `file.write(sim.run(...))` for such files, or `sim.record` with a writer if they do not fit in memory.

`file.write` and `file.run` first write to `binary.partial.h5` and rename it when it is complete. An
existing `binary.h5` can therefore never be damaged, and it is always complete. If `file.write` fails,
it removes the partial file. If `file.run` fails after its first step, the frames so far stay there.
Later calls then throw until `.overwrite` is set or the partial file is removed. A program that was
stopped from outside also leaves this file behind.

[io/run.h](../io/run.h) and `unfinished_file` in [io/files.h](../io/files.h) hold these rules. They do not
depend on HDF5.

A missing file, a missing folder or an existing file throws
`std::filesystem::filesystem_error` with the reason, as for CSV files. If another program uses the file at
that moment, the call tries again for less than a second before it throws. An HDF5 file from
another program is refused with "is not an Astro recording".

Writing a batch uses epoch zero and default gravity. Write `initial_conditions` to
supply an epoch and gravity options. Both forms store a single frame with the method
label `initial_conditions` and zero steps. Files are protected against overwrite by default.
`file.read()` returns the full trajectory. `file.load()` reads one complete state including
IDs, masses, velocities and gravity. The particles are stored by increasing ID, as in the
original system, even if the recording selected them in another order. A restart creates a
fresh solver at the selected epoch. It does not restore internal step or controller history.

`file.load()` without an index verifies the first timestamp against the recorded start. Use
`io::print(file, {.index = 0})` to inspect the first available sample even when the start was omitted.
`file.load(units)` also converts the epoch and the softening, which the file stores as plain numbers.
Indexed loads use zero-based frame numbers. Subsets and position-only files cannot restart a
simulation.

## CSV files

Link `astro_csv` to enable `io::csv` in `io.h`. A CSV file holds either particles or a trajectory. The
first line names the columns.

| Call | What it does |
|---|---|
| `file.run(sim, {.duration = years(1)})` | Run and save, unless the file already holds this run |
| `file.read()`, `file.read<float>()` | Read a trajectory with its settings |
| `file.load()`, `file.load({.index = 5})` | Load the start or a saved frame, for `make_sim` |
| `file.load(units)` | Load it in other units |
| `file.write(data)` | Write a batch, `initial_conditions` or a trajectory in its own units |
| `io::print(file)`, `io::print(file, {.index = 5})` | Print a summary or one frame |
| `file.exists()` | Check for the file |

The rules for [running, replacing and restarting](#hdf5-initial-conditions-and-restarts) are the same as for HDF5.

Particles have one line each:

```
id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
0,Sun,1,695700,0,0,0,0,0,0
1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
```

```cpp
const auto start = io::csv("solar_system.csv").load(units::astronomical);
io::print(start);
auto sim = make_sim(start, fixed::leapfrog(days(1)));
```

A trajectory has one line for each particle and saved time:

```
time [yr],id,name,mass [Msun],radius [AU],x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]
0,0,Sun,1,0.00465,0,0,0,0,0,0
0,1,Earth,3.003e-06,4.26e-05,1,0,0,0,6.282,0
```

```cpp
const auto history = sim.run(years(1));
io::csv("orbit.csv").write(history);
const auto copy = io::csv("orbit.csv").read();
```

A run has settings that do not fit into this table, so they go to files next to it:

| File | What it holds |
|---|---|
| `orbit.csv` | The particles at every saved time |
| `orbit.run.csv` | One line per setting, such as `solver.rtol,1e-10`: solver, gravity, exact units, sampling and counts |
| `orbit.diagnostics.csv` | The step data, only if the run saved any |

`write` and `run` create, replace and remove these files together, so move and copy them together too.
Reading checks that they match: the particles, the number of saved times, and the first and last time.
A file of particles needs no second file. Neither does a trajectory from another program:

- `read()` returns its frames. It has no settings, so names and masses are only checked. Plots,
  distances and `physical(history)` work, but energies throw.
- `load()` returns a state if the file has masses, velocities and units. Its gravity settings are the
  default ones, as for a file of particles. Set the softening or gravity method again if the run used them.
- `run()` integrates again and compares every frame. If all are the same, it adds the missing
  `orbit.run.csv`. At the first difference it throws and changes nothing.

The files decide the units, so nobody has to repeat them. With `orbit.run.csv`, its exact units apply.
Without it:

- `read()` uses the units of `time` and `x`, and converts the other columns to them. `history.units()`
  and `physical(history)` know them too. Without a mass column, the mass unit is the
  kilogram. A trajectory names all of its units or none. Without any, its numbers stay plain.
- `load()` uses the units of `mass` and `x` and the time in `vx`. Every column has to name its unit, and
  the velocity needs the same length as the position. If the file leaves a unit open, as with AU and
  km/s above, it throws. G depends on the units, so a guess could change the physics.
- `load(units)` works for every file. It follows the rule of `particle_batch`: a column that names a
  unit is converted, and plain numbers already use the units of the batch. A file with units therefore
  needs a batch with physical units.

| Column | Units |
|---|---|
| `id`, `name` | none. Without `id`, the particles are numbered from zero |
| `time`, for trajectories | `s`, `min`, `h`, `day`, `yr`, `Myr`, `Gyr` |
| `mass` | `kg`, `Mearth`, `Mjup`, `Msun` |
| `gm`, instead of `mass` | a length cubed over a time squared, such as `km3/s2`, `km^3/s^2` or `km³/s²` |
| `radius` | `m`, `km`, `AU`, `pc`, `kpc`, `Mpc`, `ly` |
| `x`, `y`, `z` | the same as `radius` |
| `vx`, `vy`, `vz` | a length over a time, such as `km/s` |

Columns can come in any order. `id`, `name` and `radius` may be missing, and in a trajectory without
settings also the mass and the velocity. Positions and velocities are taken as written, without moving the center of mass. A batch
orders its particles by ID, and a trajectory keeps the order of its first time.

Every time of a trajectory needs the same particles with the same names, masses and radii, in any order. The times must
increase, so sort the lines by time first.

Spaces around a field are ignored, and lines without any text are skipped. A comma, quote or line
break in a name needs quotes around the whole name, directly after the comma.

Any other problem throws `std::invalid_argument`, and the message names the line and the column:
`solar_system.csv, line 3, column 'x [AU]': 'abc' is not a finite number`. This covers missing,
unknown and repeated columns, a wrong number of fields, numbers that are not finite or do not fit,
negative masses and radii, repeated IDs, and particles that are missing at some time.

`write()` stores the shortest text that gives the same number again, so reading the file returns exactly
the same numbers in the same units. Names keep everything except the spaces around them. If one of the units has no common symbol, as in most
normalized systems, the file names none of them and holds plain numbers. For a file of particles,
nothing can then notice if `load(units)` gets other units.

An existing file is refused unless `overwrite` is set. If a write fails, for example on a full disk, it
throws `std::filesystem::filesystem_error`, removes the partial files and keeps the previous ones. A run
that fails after its first step stays in `orbit.partial.csv` and its companions.

Lines have different lengths, so loading frame 5 reads all lines before it. `run` reads every line to
recognize a finished run, because anybody can edit the file. Use HDF5 for long runs.

`analysis::differences` also compares a trajectory without settings with a run in the same length and
time units. The mass units may differ, because positions and velocities do not depend on them. Writing
such a trajectory as HDF5 drops its units, because an HDF5 file keeps them with the run settings.

The reader splits lines with [csv-parser](https://github.com/vincentlaucsb/csv-parser) and converts
numbers with `std::from_chars`. The conversions of csv-parser itself change the last digits when they
read a number, and keep only five decimals when they write one.

## FITS files

Link `astro_fits` to enable `io::fits` in `io.h`. It has the [same calls as `io::csv`](#csv-files), and the same
rules for [running, replacing and restarting](#hdf5-initial-conditions-and-restarts) as HDF5.

```cpp
const io::fits file("orbit.fits");
file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2), .sampling = {.save = every(days(10))}});
const auto history = file.read();
auto restart = make_sim(file.load({.index = 5}), fixed::leapfrog(days(1)));
```

Everything is in one file, as tables with a unit for each column:

| Table | What it holds |
|---|---|
| `PARTICLES` | One row per particle: `ID`, `NAME`, `MASS`, `RADIUS` |
| `RUN` | One row with all settings and counts, such as `SOLVER_RTOL`. `FORMAT_VERSION` is 1 |
| `TRAJECTORY` | One row per saved time: `TIME`, then `X`, `Y`, `Z`, `VX`, `VY`, `VZ`, each a list over the particles |
| `DIAGNOSTICS` | One row per sample of the step data, only if the run saved any |

A file of particles has only `PARTICLES`, which then also has the columns `X` to `VZ`. Python reads a
trajectory like this:

```python
from astropy.table import QTable
orbit = QTable.read("orbit.fits", hdu="TRAJECTORY")
orbit["X"][:, 1]    # x of the second particle at all times, with its unit
```

Settings are in a table and not in the header, because numbers in a header are texts that can lose their
last digit. All numbers come back exactly.

FITS has its own symbols for some units: `solMass`, `d` and `lyr`. The file uses them, and reading also
accepts ratios such as `km s-1`. `Mearth` and `Mjup` have no official symbol, so other programs may not
know them. As in a CSV file, a system without common symbols gives columns without units.

A file of particles can also come from another program. Capital and small letters in the column names mean
the same, and columns can come in any order. A trajectory needs its table `RUN`. Without it, `read()`,
`load()`, `run()` and `io::print()` all throw and name the missing table. For the same reason, `write()`
refuses a trajectory without settings, for example one from a CSV file of another program.

Astropy names a table only if it is told to: set `table.meta["EXTNAME"] = "PARTICLES"` before `table.write`.

Limits of the format and of the library below it:

- Names lose the spaces at their end.
- A file whose name ends with `.gz` is compressed. Its path cannot contain brackets or parentheses, because
  CFITSIO takes them for instructions there. All other paths work.
- The step data stays in memory until the run ends, because only the last table of a file can grow cheaply.
- A run that throws keeps all of its frames in `orbit.partial.fits`. A program that is killed leaves only the
  complete batches there, of up to 4,096 frames each, and no step data. The settings always match them.

EleFits ends the whole program if it cannot close a file, for example on a full disk.
[fits_file.h](../io/fits/fits_file.h) therefore closes every file through CFITSIO and throws
`std::filesystem::filesystem_error` with the reason instead.

CSV and FITS share the names, units and checks of their columns in [io/tables](../io/tables). A format only
supplies a table with `labels()`, `next()`, `number()` and `text()`. The tests that every format must pass are
in [round_trips.h](../tests/io/round_trips.h).

## Current ODE class layout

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

- [OdeBase](../core/ode/base/ode_base.h) owns the current [State](../core/ode/base/ode_state.h), time, timestep and counters. `derivative` holds velocities and accelerations.
- A solve throws instead of returning a NaN or infinite position or velocity. The base checks the initial state before the first step, the state after every 100 steps and the state that each solve returns, and throws `std::runtime_error`. Adaptive methods reject the failing step first, with `std::domain_error`. `set_icheck()` changes or disables only the check every 100 steps. If separate `step()` calls break the state, the next solve reports it, at the latest when it ends.
- `ode_euler`, `ode_euler_cromer` and `ode_leapfrog` privately inherit `ode_rk`. `ode_rk4` and all five embedded methods privately inherit both `ode_rk` and `ode_erk`.
- The base supports initialization and validation. Each method fixes its stage count internally. [OdeRK](../core/ode/util/ode_rk.h) reuses one derivative buffer per stage and resizes it when the particle count changes. `combine` in [ode_state.h](../core/ode/base/ode_state.h) builds each stage in one pass over the particles. The embedded methods pass every row of their table as a template argument, so zero weights take no time. Forward Euler and Euler–Cromer each evaluate the derivatives once per step. Forward Euler advances position with the initial velocity. Euler–Cromer uses the updated velocity.
- [Leapfrog](../core/ode/fixed/ode_leapfrog.h) uses two acceleration evaluations and one derivative buffer. It applies a half kick, a full drift and a second half kick to a trial state. The solver swaps in that state only after both evaluations succeed. Use this method for accelerations independent of velocity.

## Adaptive integration

[OdeAdaptive](../core/ode/base/ode_adaptive.h) owns timestep bounds, tolerances and retry limits. The [coefficient headers](../core/ode/util/coefficients/) contain the immutable method tables. Each solver owns its working storage.

### Gauss–Radau 15

[OdeGR15](../core/ode/adaptive/ode_gr_15.tpp) solves $r'=v$ and $v'=a(t,r,v)$. Supply the usual system callback. GR15 uses its `dvdt` field and integrates the acceleration polynomial once for velocity and twice for position. Forces may depend on velocity.

```cpp
ode::ode_gr15<double> solver(0.01);
solver.initialize(0.0, system.initial_state());
solver.set_tolerances(1e-14, 1e-9);
solver.solve(system, 10.0);
```

The solver samples the initial acceleration once per attempt. Each correction sweep visits the seven remaining [Radau nodes](../core/ode/util/coefficients/gr_15.h). A Newton correction changes the polynomial at the current node while preserving its values at earlier nodes. The sweep converges when all acceleration residuals reach the rounding scale of the polynomial evaluation. After 12 unsuccessful sweeps the solver requests half the timestep.

#### Choosing a controller

`ode_gr15` defaults to `controller::prs23`, also the default in [REBOUND's IAS15](https://rebound.hanno-rein.de/integrators/ias15/). To compare controllers on the same initial conditions, use independent solvers and the same physical duration.

```cpp
using gr15 = ode::ode_gr15<double>;
gr15 adaptive(0.01);
gr15 baseline(0.01, gr15::controller::global);

for (auto* run : {&adaptive, &baseline})
{
    run->initialize(0.0, system.initial_state());
    run->set_tolerances(0.0, 1e-9);
    run->solve(system, 10.0);
}
```

Compare energy drift and trajectory error at the same time alongside `get_neval()`, `get_nstep()` and `get_nreject()`. Equal tolerances can give different accuracy. Use `get_controller()` to inspect the selection. Calling `set_controller(gr15::controller::global)` changes the rule for the next proposal and preserves the current timestep, state and history.

**PRS23** is useful when a small subsystem changes rapidly while a different body dominates the acceleration. GR15 differentiates each body's acceleration polynomial at the endpoint to estimate jerk $j$ and snap $s$. The shortest valid timescale sets one shared timestep.

$$
\tau_i = \sqrt{\frac{2\|a_i\|^2}{\|j_i\|^2+\|a_i\|\|s_i\|}},
\qquad
h_{\rm next}=\min_i \tau_i (5040\,\epsilon_i)^{1/7}.
$$

Use zero absolute tolerance for the standard relative rule. Astro also supports an acceleration floor through $\epsilon_i=\mathrm{rtol}+\mathrm{atol}/\|a_i\|$. A positive absolute tolerance loosens the restriction for weak accelerations. Bodies with zero initial or endpoint acceleration or constant acceleration supply no timescale. If none apply, the controller proposes fourfold growth. PRS23 retries a converged step when the proposal is below one quarter of the attempted step. It caps growth at fourfold.

**Global** retains the earlier coefficient criterion. Choose it for comparisons with prior runs or to control the highest polynomial coefficient directly. With normalized time $u$ and $a(u)=a_0+b_0u+\dots+b_6u^7$, the error estimate is

$$
E = \frac{\max |b_6|}{\mathrm{atol} + \mathrm{rtol}\max |a_{\mathrm{end}}|}.
$$

Both maxima cover all bodies and axes. Global accepts $E \le 1$ and proposes a step factor of $0.9 E^{-1/7}$ limited to $[0.25,4]$. A zero seventh coefficient allows fourfold growth. Use positive absolute tolerance if acceleration can vanish.

Use Global with `double`. In `float`, rounding noise can dominate $b_6$, and a smaller step does not reduce that noise. Step counts then depend on the last digits of the input, and the step can shrink until the run throws `std::range_error` with "Timestep must advance time to a finite value".

Both modes default to zero absolute tolerance and relative tolerance `1e-9` for double or `1e-3` for float. Both obey the configured timestep bounds and retry limit. Prefer double for orbital accuracy studies.

#### Prediction error correction

For each trial, GR15 translates the last accepted polynomial using the actual timestep ratio. Let $E_n$ be the translated coefficients before correction and $B_n$ the coefficients after convergence. The next sweep starts from $E_{n+1} + (B_n - E_n)$. This can save force evaluations when extrapolation errors repeat. It can also cost extra sweeps when errors change rapidly. The correction affects only the starting guess.

Rejected attempts and failed callbacks leave the accepted history intact. A reset or timestep increase above fourfold starts with constant acceleration and clears the correction on acceptance. Reset after changing the force law.

**Future work** — Measure long-term energy drift before adding compensated accumulation. Profile correction sweeps before adding stagnation detection.

## Fixed-step integration

[OdeFixed](../core/ode/base/ode_fixed.h) continues from the current state. Each call preserves the configured timestep and accumulates step and evaluation counts.

**The default can take zero steps.** `solve` uses `fixed_step_nearest`. A duration shorter than half the configured timestep can leave the clock and state unchanged. Ties favor the earlier time. Select `endpoint::exact` when reaching the requested time matters.

With a timestep of 1.0, each example below starts at time zero.

| Call | Final time |
|---|---:|
| `solver.solve(system, 0.4)` | 0.0 |
| `solver.solve(system, 0.4, endpoint::exact)` | 0.4 |
| `solver.solve_steps(system, 3)` | 3.0 |

Only `exact` can shorten the last step. Use `fixed_step_before` to stay at or before the target, or `fixed_step_after` to reach or pass it.

### Classical Runge–Kutta (RK4)

[OdeRK4](../core/ode/fixed/ode_rk_4.tpp) stores four slopes in `ode_rk<real, 4>`. [OdeERK](../core/ode/util/ode_erk.h) reuses one trial state. Each trial starts from the same particle positions and velocities $y_n=(\mathbf r_n,\mathbf v_n)$. The callback supplies both derivatives $f=(\dot{\mathbf r},\dot{\mathbf v})$.

$$
\begin{aligned}
k_1 &= f(t_n,y_n) \\
k_2 &= f(t_n+h/2,y_n+h k_1/2) \\
k_3 &= f(t_n+h/2,y_n+h k_2/2) \\
k_4 &= f(t_n+h,y_n+h k_3) \\
y_{n+1} &= y_n + \frac{h}{6}(k_1+2k_2+2k_3+k_4)
\end{aligned}
$$

RK4 swaps in the weighted solution after all four evaluations succeed. If a callback throws, the time, step count and solution stay unchanged. Completed evaluations still count.

### Adams–Bashforth (AB4)

[OdeAdamsBashforth](../core/ode/fixed/ode_adams_bashforth.tpp) starts with three RK4 steps, saving the first slope of each. With equally spaced samples $f_i=f(t_i,y_i)$, each subsequent step needs just one new evaluation.

$$
y_{n+1}=y_n+\frac{h}{24}(55f_n-59f_{n-1}+37f_{n-2}-9f_{n-3})
$$

History persists across solve calls. A change in step length starts a new sequence with RK4. This includes a shortened `exact` step and the return to the configured timestep. Reset the solver when changing the force law or its parameters so old slopes are discarded.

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

[Vec3SoA](../math/storage/vec3_soa.h) stores each coordinate in a separate resizable array. The solver uses it for positions, velocities and their derivatives. Exchange two of them, or two states, with `std::ranges::swap`, which needs no temporary. [Vec2SoA](../math/storage/vec2_soa.h) currently holds exactly three 2D vectors.

The solver classes live in [ode/](../core/ode/ode.h).

- [vec.h](https://github.com/daebecodin/astro-units/blob/main/include/math/vector/vec.h) provides `add_scaled(start, direction, scale)` and
  `weighted_sum(a, p, b, q)`. Each component stays one fused expression.
- Measure recorded vectors with `vec::detail::nan_safe_magnitude(v)`, which keeps a NaN visible.
  Solvers use the faster `vec::magnitude(v)`, because they check every coordinate themselves.
- [coordinates.h](../math/vector/coordinates.h) provides the concepts `soa` and `vector_of<real>`.
  When a function has the same body for `vec2` and `vec3`, write it once with the template parameter
  `vector_of<real> Vector`. Keep two overloads when the bodies name the components.
- [numerical.h](https://github.com/daebecodin/astro-units/blob/main/include/math/numeric/numerical.h) provides `roundoff(count)` and
  `relative_roundoff(a, b, count)` for tolerances in multiples of machine epsilon.
- [distribution.h](../math/statistics/distribution.h) provides `quantile` and `quantiles`,
  which interpolate between sorted values. `quartile<double>::ranks` names the three quartiles.
- [conservation.h](../core/analysis/system/conservation.h) provides
  `analysis::relative_change(value, initial)`, the signed $(E-E_0)/|E_0|$. It is empty when
  the initial value is zero.

### Synchronized WHFast

[JacobiTransform](../core/physics/orbit/jacobi.h) takes an ordered mass span and the gravitational constant in matching units. Apply the same transform to positions and velocities. Slot zero represents the system barycenter and drifts freely. Each other slot describes a body relative to the center of mass of the preceding bodies.

[The Kepler solver](../core/physics/orbit/kepler.h) advances one relative orbit with `propagate_kepler(position, velocity, mu, dt)`. Supply `transform.gravitational_parameter(i)` for that orbit.

[OdeWHFast](../core/ode/fixed/ode_whfast.tpp) performs a Kepler half drift, one midpoint interaction kick and a second half drift. It returns synchronized Cartesian coordinates after each step. The callback supplies full accelerations. The kick converts them to Jacobi coordinates and removes the Kepler acceleration already integrated by the drifts.

Place a positive-mass primary first, then order bodies from inner to outer. Use a constant step for long runs and avoid close encounters. The baseline method is second order without symplectic correctors.
