# Simulation

```cpp
auto sim = make_sim(stars, fixed::leapfrog(days(1)));
const auto history = sim.run(years(2), {.save = every(days(10))});
```

`make_sim` takes the bodies and an integrator. A named batch is copied, and a temporary one is moved in.

## Move forward in time

| Call | Effect |
|---|---|
| `sim.run(duration, options)` | Integrate and return the recording |
| `sim.run_steps(count, options)` | The same for a number of accepted steps |
| `sim.solve(duration)` | Integrate without saving |
| `sim.solve_steps(count)`, `sim.step()` | Take steps without saving |
| `sim.reset()` | Go back to the start |

A second `run` goes on from the current time. A duration can be a quantity, such as `years(2)`, or a plain number in the
time unit of the simulation. A run throws if a position or velocity becomes NaN or infinite.

## Where a run ends

`run` ends exactly at the requested time, so the last step of a fixed method can be shorter. Set `.endpoint` to keep full
steps:

| `endpoint` | A fixed method stops |
|---|---|
| `exact` | At the requested time (default of `run`) |
| `fixed_step_nearest` | At the closest full step |
| `fixed_step_before` | At the last full step before or at the time |
| `fixed_step_after` | At the first full step at or after the time |

Adaptive methods always use `exact` and throw for any other choice.

## Read the current state

| Call | Returns |
|---|---|
| `sim.time()`, `sim.timestep()` | Plain numbers in simulation units |
| `sim.position(id)`, `sim.velocity(id)` | A vector of plain numbers |
| `sim.mass(id)`, `sim.radius(id)`, `sim.mu(id)` | Mass, radius and $Gm$ of one body |
| `sim.state()` | All positions and velocities. Copy it to keep it, because it changes with every step |
| `sim.solver()` | The integrator with its counters, such as `get_neval()` |
| `physical(sim)` | The same data with units |

## Threads

`sim.set_threads(5)` lets several processor cores calculate gravity. The number includes the thread that runs the
simulation, and the default is one.

- The number of fast cores is a good start. Slower cores only help with thousands of bodies.
- Threads help from about 60 bodies on. They change the speed and not the result.
- The one exception is direct gravity with softening. A single thread adds its terms in another order, so the last digits
  can differ.
- A copy of the simulation starts its own threads.

## Reports and integrator settings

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

The example assumes a batch with physical scales. See [the figure-eight example](https://github.com/daebecodin/astro/blob/main/examples/figure_eight.cpp).
`sim.run(duration)` is silent. `sim.report(io::console{}).run(duration)` prints
settings, throttled progress and a summary. A named reporter reuses the same settings
across simulations. The wrapper borrows the simulation and copies the reporter.
Set `.progress = false` to suppress progress. `.format` holds the number style and the
destination, as in `.format = {.precision = 4, .output = &stream}`.
`io::print` takes the same `io::format`, so one style works for every report. It accepts
batches, initial conditions, live simulations, trajectories, HDF5 files and benchmark
results. See [the headless example](https://github.com/daebecodin/astro/blob/main/examples/simulation.cpp).

A custom reporter provides `begin(run, target)`, `update(time)` and `end(run)`. Its `begin`
can take the resolved endpoint policy as a third argument. `io::console` uses it to round
the estimated step count the way the solver will.

`sim.run(duration)` ends exactly at the requested time, so the last step of a fixed method can
be shorter. Set `{.endpoint = endpoint::fixed_step_nearest}` to take full steps only.
`sim.run_steps(count)` takes a fixed number of accepted steps instead. Adaptive methods always
end at the requested time.
`run_options::save_velocities` defaults to true. Disabling it omits velocity samples from
the recording. The integrator still evolves the full state.

## Share one system between simulations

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

Each integrator starts with a copy of the initial state. The [simulation](https://github.com/daebecodin/astro/blob/main/core/simulation/simulation.h) passes the system to the integrator for derivative evaluations. It requires no plotting backend and stores no trajectory history.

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
