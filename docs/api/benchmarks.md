# Benchmarks

`bench` runs several integrators on the same system and measures their time and their energy error:

```cpp
using enum integrator;
constexpr astro::methods methods{integrators{leapfrog, dopri54}, steps{0.1, 0.05}, tolerances{1e-6, 1e-9}};
const auto benchmarks = bench(presets::binary(), methods).run(20);
io::print(benchmarks);
```

This makes one row for every combination. Fixed methods ignore the tolerances.

## Options

`bench(system, methods, {.trials = 10})`

| Option | Default | Meaning |
|---|---|---|
| `.trials` | 5 | Timed runs of each row. The result is their median |
| `.warmup` | 1 | Runs before the timing starts |
| `.save_every` | 1 | Which accepted steps the energy curve contains |
| `.save_interval` | Not set | Also compare all runs at the same times |
| `.diagnostics` | on | Record step sizes and rejected steps |

The trials of all rows take turns, so a slow moment of the computer does not hit only one method. The energy curve comes
from a separate run, so measuring it does not cost time in the trials.

## Add methods one by one

```cpp
astro::bench compare(presets::binary());
compare.against<fixed::rk4>(steps{.02, .01});                                 // 2 rows
compare.against<adaptive::dopri54>(steps{.02, .01}, tolerances{1e-6, 1e-8});  // 4 rows
compare.reference<adaptive::gr15>(.01);                                       // also measures the position error
```

The rows follow the arguments: all tolerances for the first step, then all for the next one. Each row starts with a fresh
solver. Without tolerances, an adaptive method uses its default ones. Giving a tolerance to a fixed method here throws,
because it would have no effect.

## Figures

`plots::comparison` draws the result: `energy_vs_runtime()`, `error_vs_runtime()`, `error_vs_time()` and `cost_vs_error()`.

A run time depends on your computer. To compare methods independent of it, count the force evaluations, as in
[Choosing an integrator](../research/integrators.md).
