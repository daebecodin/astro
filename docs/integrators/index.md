# Integrators

An integrator moves all bodies forward in small steps. **Fixed** methods always take the step you set. **Adaptive** methods
estimate their error and choose the step themselves.

| Method | Order | Force evaluations for a step | Good for |
|---|---|---|---|
| [`fixed::leapfrog`](leapfrog.md) | 2 | 2 | Long runs and clusters. The energy error stays bounded |
| [`fixed::whfast`](whfast.md) | 2 | 1 | Planets around one heavy star, for a very long time |
| [`fixed::rk4`](rk4.md) | 4 | 4 | Short, smooth problems |
| [`fixed::adams_bashforth`](adams-bashforth.md) | 4 | 1 | Smooth problems with expensive forces |
| [`fixed::euler`, `fixed::euler_cromer`](euler.md) | 1 | 1 | Teaching and tests |
| [`adaptive::rkf45`, `dopri54`, `vern65`](embedded.md) | 5, 5, 6 | 6, 7, 9 | Moderate accuracy |
| [`adaptive::rkf78`, `vern98`](embedded.md) | 8, 9 | 13, 16 | High accuracy on smooth orbits |
| [`adaptive::gr15`](gr15.md) | 15 | Varies | Very high accuracy and close encounters |

`vern98` is a good first choice for smooth orbits, and `gr15` for very high accuracy.

[Accuracy for the same work](../plots/integrators.html){ .plot }

*Lower and further left is better. [Choosing an integrator](../research/integrators.md) explains this figure.*

## Set it up

```cpp
auto a = make_sim(stars, fixed::leapfrog(days(1)));
auto b = make_sim(stars, adaptive::gr15({.dt = days(1), .rtol = 1e-10}));
```

| Setting | Methods | Default | Meaning |
|---|---|---|---|
| `.dt` | All | Required | The step, or the first step of an adaptive method |
| `.rtol` | Adaptive | $10^{-6}$, `gr15` $10^{-9}$ | Relative tolerance |
| `.atol` | Adaptive | $10^{-6}$, `gr15` 0 | Absolute tolerance in simulation units |
| `.min_dt`, `.max_dt` | Adaptive | No limit | The range of the step |
| `.max_retries` | Adaptive | 100 | How often one step may be rejected |

`.dt` has no default, because a good step depends on the system. About 1/100 of the shortest period is a reasonable start
for `leapfrog`. Always check it with a smaller one.

## Fixed steps

[OdeFixed](https://github.com/daebecodin/astro/blob/main/core/ode/base/ode_fixed.h) continues from the current state. Each call preserves the configured timestep and accumulates step and evaluation counts.

**The default can take zero steps.** `solve` uses `fixed_step_nearest`. A duration shorter than half the configured timestep can leave the clock and state unchanged. Ties favor the earlier time. Select `endpoint::exact` when reaching the requested time matters.

With a timestep of 1.0, each example below starts at time zero.

| Call | Final time |
|---|---:|
| `solver.solve(system, 0.4)` | 0.0 |
| `solver.solve(system, 0.4, endpoint::exact)` | 0.4 |
| `solver.solve_steps(system, 3)` | 3.0 |

Only `exact` can shorten the last step. Use `fixed_step_before` to stay at or before the target, or `fixed_step_after` to reach or pass it.

## Safety checks

Every solve checks the state at the start, every 100 steps and at the end. A NaN or infinite value throws and is never
returned as a result.
