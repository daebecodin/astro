# Recording

A run saves every step unless you ask for less:

```cpp
const auto history = sim.run(years(2));                                       // saves every step
const auto later = sim.run(years(2), {.save = every(days(10))});              // goes on from the current time
const auto fifth = sim.run(years(2), {.save = every_steps(5)});               // every fifth step
const auto chosen = sim.run(years(2), {.save = at_times({years(6.5), years(7)})}); // times since the start

sim.reset();         // back to the start
sim.solve(years(1)); // runs without saving
```

A run ends exactly at the requested time. It throws if a position or velocity becomes NaN or infinite.

## Recording trajectories

[Recorder](https://github.com/daebecodin/astro/blob/main/core/simulation/recording/recorder.h) samples the solution after each accepted step. [Trajectory](https://github.com/daebecodin/astro/blob/main/core/simulation/trajectory/trajectory.h) owns the saved frames independently of the simulation. Each [chunk](https://github.com/daebecodin/astro/blob/main/core/simulation/trajectory/chunk.h) holds consecutive frames in separate coordinate arrays. A frame borrows read-only spans. Keep the trajectory alive while using a frame or path.

| Call | Use it for | A fixed method ends at |
|---|---|---|
| `sim.run(duration, options)` | One run that returns a new trajectory | The exact time |
| `sim.run_steps(count, options)` | The same for a number of steps | The last full step |
| `sim.record(duration, recorder)` | The first part of a run with your own recorder | The nearest full step |
| `sim.record(duration, recorder, storage)` | Later parts, or your own storage | The nearest full step |

`sim.record_steps()` takes a recorder in the same two ways. `record` keeps full steps by default,
because a shortened step in every part of a run hurts methods that reuse earlier steps, such as
Adams–Bashforth. Pass `endpoint::exact` as the last argument to change that.

[run_options](https://github.com/daebecodin/astro/blob/main/core/simulation/recording/run_options.h) holds the settings for `sim.run()`,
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
[save_schedule.h](https://github.com/daebecodin/astro/blob/main/core/simulation/recording/save_schedule.h) defines the choices.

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

## Sampling between steps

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

The [time sampler](https://github.com/daebecodin/astro/blob/main/core/simulation/recording/time_sampler.h) computes targets from the first time plus an integer multiple of the interval. Consecutive calls with the same destination share that grid. Advancing without recording starts a new grid on resumption. Skipped intervals produce no samples.

At a step boundary the sampler stores the accepted solution and merges roundoff-sized timestamp differences. Inside a step it uses a cubic Hermite polynomial matching position and velocity at both ends. Its derivative supplies the sampled velocity. Even position-only recording needs endpoint velocities for interpolation. The sampler retains the previous selected state and reuses a temporary output buffer.

**Accuracy limit.** Interpolated points can be less accurate than the accepted states of high-order solvers. A smaller output interval gives more samples of the same polynomial. For close encounters, reduce the integration step or adaptive maximum timestep and check convergence. Use step-based recording to inspect the solver's actual accepted states.

## Explicit recording times

Pass a nonempty, strictly increasing list of finite absolute times to `at_times`. Plain numbers and times with units can be mixed. For a `std::vector<double> values`, write `at_times({values.begin(), values.end()})`.

```cpp
nbody::recorder<double> requested({.save = nbody::at_times({0.1, 0.35, 1.0}), .initial = false, .final = false});
auto history = sim.record(0.5, requested);
sim.record(0.5, requested, history);
```

Starting at zero, the first call saves 0.1 and 0.35. The second saves 1.0. The same interpolation applies between accepted steps. Explicit times use exact comparisons so adjacent targets stay distinct. Resuming after a gap skips missed targets. The default boundary flags add the initial state and each call's endpoint unless already saved. Disabling them still keeps explicitly requested boundaries.

`history.metadata()->settings->save_times` holds the full requested list. Read frame times for the samples actually stored.

## Record in several parts

- The two-argument overloads start a fresh recording at the current simulation time. They reset the recorder's cadence and sample count.
- The three-argument overloads append to caller-owned storage. Continue with the same recorder and destination. Only steps taken during recording count toward the cadence.
- Each simulation run has an internal identity. Copying or resetting a simulation starts an independent run, even when the system, solver and time match. Moving a simulation preserves its recording session.
- To switch runs, call `recorder.reset()` and supply a fresh destination, or use the two-argument overload to start a new trajectory.
- `sample_count()` counts successful writes. An output exception propagates after any already accepted step. The simulation stays at that accepted state.

## Run metadata

[RunMetadata](https://github.com/daebecodin/astro/blob/main/core/simulation/recording/metadata.h) stores the first and last recording times, successful samples and counts of accepted steps, rejected attempts and force evaluations. Counters exclude work before recording and between recording calls. The time bounds include the endpoints even when neither endpoint is saved.

The recorder and trajectory share immutable settings. These include the method, initial timestep proposal, adaptive tolerances and limits when applicable, GR15 controller, gravity configuration, sampling options, unit labels, total particle count and recorded particle properties in column order. Physical batches record numerical length, GM and time references and their unit system mode.

Four accessors on `run_settings` borrow related fields: `solver()`, `source()`, `cadence()` and `contents()`. Use one when you need the whole group. For one or two values, name the field, as in `settings->initial_dt`.

```cpp
const auto &[name, method, dt, adaptive] = history.metadata()->settings->solver();
```

Settings, physical scales, recorded particles and gravity configurations compare exactly with `==`. `run_counts` supports `+=` to combine segments and `-` for the work between two readings of the same counters.

Display labels alone never establish physical scales. Metadata describes a run and does not contain restartable solver state or the initial conditions of omitted bodies.

After recording, use `history.metadata()` or `recorder.metadata()`. A manually populated trajectory can have no metadata. Resetting the recorder leaves existing history intact.

## Read a recording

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
