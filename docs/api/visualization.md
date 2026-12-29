# Visualization

Include `plot.h` and link `astro_plots`. The figures come from [astro-plot](https://daebecodin.github.io/astro-plot/), so
everything in its documentation works here as well.

## Orbits

```cpp
auto orbit = plots::trajectory::xy(history);                   // also xz, yz and xyz
orbit.animate().show({.playback = true});                      // with a play button and a slider
plots::trajectory::xy<units::kilometer>(history).show();       // choose the unit
```

[Binary star](../plots/binary.html){ .plot }

A recording knows its times, so `.animate()` needs no arguments. It plays for ten seconds.

## Measurements over time

```cpp
const plots::measurements measured(history);
plots::figure::xy().line(measured.time(), measured.energy_error()).show();
```

| Call | Shows |
|---|---|
| `time()` | The recorded times, for the x axis |
| `kinetic_energy()`, `potential_energy()`, `total_energy()` | Energies |
| `energy_error()` | $(E - E_0)/\lvert E_0\rvert$ |
| `linear_momentum()`, `angular_momentum()` | The x, y and z parts as a group |
| `momentum_error()`, `angular_momentum_error()` | The size of the change since the start |
| `center_of_mass_drift()` | The distance from the straight path that the center should follow |

The changes compare with the first frame, so the recording must contain the start.

## Two runs, or a benchmark

```cpp
const plots::comparison runs(history, saved);                  // two recorded runs
plots::matrix({runs.xy(), runs.energy_error()}).show();

const plots::comparison cost(benchmarks);                      // or a benchmark
plots::matrix({cost.error_vs_runtime(), cost.cost_vs_error()}).show();
```

## Save

```cpp
plots::plotly::save(orbit, {.file = "orbit", .folder = "output"});       // output/orbit.png
plots::plotly::save(orbit, {.file = "orbit.html", .folder = "output"});  // the interactive page
```

For a window instead of the browser, include `plots/implot.h`, link `plots_gui` and call `plots::implot::show(orbit)`.
