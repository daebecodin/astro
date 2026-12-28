# Astro

Astro is a header-only C++23 library for gravitational N-body simulations, orbital dynamics, and numerical experiments.

## Features

- Direct Newtonian gravity, vectorized for softened systems, and Barnes–Hut gravity
- Six fixed-step and five adaptive integrators
- Dimensionally checked physical quantities and normalized unit systems
- Cartesian and Keplerian initial conditions
- Binary, planetary, and Solar System presets
- CSV files for initial conditions and trajectories, with a unit for each column
- Trajectory recording, with optional HDF5 and FITS files that can be reused and restarted
- Orbital measurements and conservation diagnostics
- Runtime and accuracy benchmarks across integrators
- Optional interactive 2D and 3D plots with synchronized playback and PNG export

## Quick start

Simulate two solar-mass stars in a circular orbit, separated by 2 AU. Advance the system in one-day steps and record positions and velocities every 10 days.

```cpp
#include "astro.h"

using namespace astro;

auto stars = presets::binary(
    {.name = "A", .mass = solar_masses(1)},
    {.name = "B", .mass = solar_masses(1)},
    {.semi_major_axis = au(2)},
    units::astronomical
);

auto sim = make_sim(stars, fixed::leapfrog(days(1)));

const auto history = sim.run(years(2), {.save = every(days(10))});

const auto data = physical(history);
const auto results = analyze(history);

const auto times = days(data.times());
const auto energy = results.total_energy();
```

`run` ends exactly at the requested time. To choose other times to save, use `every_steps(5)` or `at_times({days(1), years(2)})`. A run throws if a position or velocity becomes NaN or infinite.

Read one body at one saved time by frame and particle ID.

```cpp
const auto [position, velocity] = history[0, history.ids().front()];
```

## Load particles from a CSV file

Each line holds one particle, and each column can name its unit.

```
id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
0,Sun,1,695700,0,0,0,0,0,0
1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
```

This file mixes AU and km/s, so `load` asks which units the particles should use, and converts everything to them. If something is wrong, the error names the line and the column.

```cpp
#include "io.h"

const auto start = io::csv("solar_system.csv").load(units::astronomical);
io::print(start);

auto sim = make_sim(start, fixed::leapfrog(days(1)));
```

`io::csv("copy.csv").write(start.particles)` saves the batch again without changing a digit. That file has one set of units, so `load()` reads it without asking.

A trajectory is written the same way, with one line per particle and saved time. Spreadsheets and pandas can open it directly.

```cpp
const auto history = sim.run(years(1));
io::csv("orbit.csv").write(history);
```

```
time [yr],id,name,mass [Msun],radius [AU],x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]
```

`io::csv("orbit.csv").read()` reads it back in the units of the file, without losing a digit. The settings of the run are next to it in `orbit.run.csv`, so keep the two files together. Without the settings, `read()` still gives plots and distances, `load()` still gives a state with default gravity settings, and `run` repeats the run to bring the file back. The [file format](doc/architecture.md#csv-files) lists all columns and units.

## Save, reuse and restart

`io::hdf5`, `io::csv` and `io::fits` have the same functions. HDF5 is smaller and faster than CSV, which any program can read. Astronomy programs such as TOPCAT and Astropy open FITS files directly. `file.run` integrates once and writes the run straight to disk. If the file already holds the same finished run, it does nothing. A file with another run raises an exception and stays unchanged, unless you add `.overwrite = true`. The run uses a copy of the simulation, so `sim` stays at its start.

```cpp
#include "io.h"

const io::hdf5 file("binary.h5");
const auto sim = make_sim(stars, fixed::leapfrog(days(1)));
file.run(sim, {.duration = years(2)});
const auto reference = file.read();

auto precise = make_sim(file.load(), adaptive::dopri54(days(1)));
const auto comparison = precise.run(years(2), {.save = every(days(10))});
```

## Compare and plot

`astro::bench` measures runtime and error for each combination of integrator, timestep and tolerance. `plots` draws recordings and benchmark results.

```cpp
#include "plot.h"

using enum integrator;
constexpr astro::methods methods{integrators{leapfrog, dopri54}, steps{.1, .05}, tolerances{1e-6, 1e-9}};

const auto benchmarks = bench(presets::binary(), methods).run(20);
const plots::comparison compare(benchmarks);
plots::matrix({compare.error_vs_runtime(), compare.cost_vs_error()}).interface().show();

plots::trajectory::xy(history).show();
```

## Physical units

Astro checks dimensions at compile time. Use the same functions to create quantities and convert results between compatible units. They also convert whole lists, such as the recorded times above.

```cpp
const auto radius = au(1);
const auto mu = constants::solar_gm;

const auto speed = kilometers_per_second(circular_velocity(radius, mu));
const auto period = days(orbital_period(radius, mu));
```

Print a quantity with its unit through `std::format` or `std::println`. The format applies to the number. `io.h` includes the support, or include `units/quantity/format.h` on its own.

```cpp
std::println("{}", kilometers(5));            // 5 km
std::println("{:.3f}", au(1.52366));          // 1.524 AU
std::println("{:.2f}", degrees(23.44));       // 23.44 deg
std::println("{}", au(1, 0, 0));              // (1, 0, 0) AU
std::println("{}", kilograms(3) * meters(2)); // 6 kg m
```

A named unit prints the stored number without converting it. A product or quotient without a name of its own prints in SI base units. Convert first to choose another unit, as in `kilometers(radius)`.

Choose SI, astronomical, galactic, normalized, or custom units. Plain numbers use the simulation's selected units.

## Numerical integrators

| Fixed-step | Adaptive |
|---|---|
| Euler | RKF45 |
| Euler–Cromer | DOPRI54 |
| Leapfrog | RKF78 |
| RK4 | Vern65 |
| Adams–Bashforth | Vern98 |
| WHFast | GR15 |

Choose a method from `fixed` or `adaptive` and give it a timestep `dt`. Adaptive methods start with that step and also accept tolerances. Vern98 is a good first choice for smooth orbits, and GR15 for very high accuracy.

```cpp
auto stepped = make_sim(stars, fixed::rk4({.dt = days(1)}));
auto adjusted = make_sim(stars, adaptive::gr15({.dt = days(1), .rtol = 1e-10}));
```

If the step is the only setting, `fixed::rk4(days(1))` means the same.

## Several threads

Gravity runs on one thread by default. From about 60 bodies on, a simulation gets faster with more of them. The number of fast processor cores is a good start.

```cpp
auto sim = make_sim(cluster, fixed::leapfrog(days(1)));
sim.set_threads(5);
```

Threads change the speed and not the result. The one exception is direct gravity with softening, where a single thread rounds the last digits differently.

## Build and test

The library is header-only, so a C++23 compiler is enough to try it.

```sh
mkdir -p build
clang++ -std=c++23 -O2 -I. examples/simulation.cpp -o build/simulation
./build/simulation
```

The tests and the optional parts also need CMake 3.23 or newer and Conan 2.

```sh
conan create io/conan/csv-parser   # once, installs csv-parser 5.11
conan build . --build=missing
ctest --preset conan-release --output-on-failure
```

Add these options to the Conan command for the optional parts.

| Option | Enables |
|---|---|
| `-o '&:with_hdf5=True'` | HDF5 storage |
| `-o '&:with_fits=True'` | FITS files with `io::fits`, through [EleFits](https://github.com/CNES/EleFits) |
| `-o '&:with_plots=True'` | Plots, the interactive window and the plotting [examples](examples) |

Plots need a patched version of ImPlot3D. Install it once, before the first build with plots.

```sh
conan create plot/conan/implot3d --build=missing
```

FITS needs EleFits, which is not on ConanCenter. Install it once as well. It is under the LGPL 3, so read the [license notes](doc/build.md#fits) before you share a program that contains it.

```sh
conan create io/conan/elefits --build=missing
```

To use Astro in your own CMake project, add it as a subdirectory.

```cmake
add_subdirectory(astro)
target_link_libraries(my_app PRIVATE astro)
```

All tests pass on macOS with Clang 23, Clang 20 and Apple Clang 17. GCC 16 passes them too, but cannot build the plot window. Linux and Windows are not tested yet.

The [build guide](doc/build.md) covers CMake without Conan, GCC and the example programs.

## Documentation

- [Building and running](doc/build.md)
- [Architecture and API guide](doc/architecture.md)
- [Astronomical presets](doc/presets.md)
- [Scientific plotting](doc/plotting.md)
- [Intended research](doc/research.md)
- [Planned work](doc/todo.md)
