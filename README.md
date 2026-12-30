# astro

A header-only **C++23** library for gravitational N-body simulations. Set up bodies with real units, integrate their orbits, then measure, save and plot the result.

**[Documentation](https://daebecodin.github.io/astro/)**

![standard](https://img.shields.io/badge/std-c%2B%2B23-blue.svg)
![license](https://img.shields.io/badge/license-MIT-orange.svg)

```cpp
#include "astro.h"
#include "io.h"
#include "plot.h"

#include <print>

int main()
{
    using namespace astro;
    using namespace plots::trajectory;

    const auto stars = presets::binary(
        {.name = "A", .mass = solar_masses(1)},
        {.name = "B", .mass = solar_masses(1)},
        {.semi_major_axis = au(2)},
        units::astronomical);

    auto sim = make_sim(stars, fixed::leapfrog(days(1)));
    const auto history = sim.run(years(2), {.save = every(days(10))});

    const auto data = physical(history);
    const auto star = history.ids().front();
    std::println("{:.2f}", au(data.position(0, star)));                               // (-1.00, 0.00, 0.00) AU
    std::println("{:.2f}", kilometers_per_second(magnitude(data.velocity(0, star)))); // 14.89 km/s

    xy(history).show(); // opens in the browser
}
```

## Contents

- [Features](#features)
- [Requirements](#requirements)
- [Cheat sheet](#cheat-sheet)
- [Integrators](#integrators)
- [Files](#files)
- [Install](#install)
- [Use it in your project](#use-it-in-your-project)
- [Documentation](#documentation)
- [License](#license)

## Features

- **Units that are checked.** Adding a length to a time is a compile error. They come from [astro-units](https://github.com/daebecodin/astro-units).
- **Twelve integrators.** Six with a fixed step and six that choose their step themselves.
- **Two gravity solvers.** Exact direct sums, vectorized for softened systems, and Barnes–Hut for many bodies.
- **Ready-made systems.** Binaries, planets with their moons and the whole Solar System.
- **Files you can reuse.** Save a run as HDF5, CSV or FITS, read it back or continue from it.
- **Measurements.** Energy, momentum and orbital elements, and how far they drift.
- **Benchmarks.** Compare the speed and the error of integrators.
- **Plots.** 2D and 3D orbits with playback, in the browser or a window. They come from [astro-plot](https://github.com/daebecodin/astro-plot).

## Requirements

You need a **C++23** compiler. The tests, files and plots also need CMake 3.23 or newer and Conan 2.

| Compiler | Status, on macOS |
|---|---|
| Clang 23 | Passes all tests, with plots |
| Clang 20, Apple Clang 17, GCC 16 | Pass all tests. Plots are not tested |

The plot window does not build with GCC on macOS, because SDL needs Clang there. Linux and Windows are not tested yet.

## Cheat sheet

`astro.h` holds the simulation, `io.h` files and printing, and `plot.h` the plots. The examples assume `using namespace astro;`.

**Create bodies**

```cpp
auto stars = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)},
                             {.semi_major_axis = au(2)}, units::astronomical);
auto planets = presets::solar_system({.moons = true});

particle_batch bodies(units::astronomical, presets::bodies::sun);
const auto earth = bodies.add(presets::bodies::earth, presets::orbits::earth);
bodies.add({"Probe", 0}, {.semi_major_axis = au(1.5), .eccentricity = 0.2});                    // orbits the Sun
bodies.add({"Comet", kilograms(1e14)}, au(5.0, 0.0, 0.0), kilometers_per_second(0.0, 10.0, 0.0)); // position, velocity
```

**Simulate**

```cpp
auto sim = make_sim(stars, fixed::leapfrog(days(1)));
auto precise = make_sim(stars, adaptive::gr15({.dt = days(1), .rtol = 1e-10}));

// takes the bodies out of the batch
auto system = make_system(bodies, {.softening = au(0.001), .gravity = gravity_solver::barnes_hut});
auto crowd = make_sim(system, fixed::leapfrog(days(1)));
crowd.set_threads(5);                                          // helps from about 60 bodies on
```

**Run and record**

```cpp
const auto history = sim.run(years(2));                                       // saves every step
const auto later = sim.run(years(2), {.save = every(days(10))});              // goes on from the current time
const auto fifth = sim.run(years(2), {.save = every_steps(5)});               // every fifth step
const auto chosen = sim.run(years(2), {.save = at_times({years(6.5), years(7)})}); // times since the start

sim.reset();         // back to the start
sim.solve(years(1)); // runs without saving
```

A run ends exactly at the requested time. It throws if a position or velocity becomes NaN or infinite.

**Read the result**

```cpp
const auto first = history.ids().front(), second = history.ids().back();
const auto [position, velocity] = history[0, first];           // plain numbers, in the units of the simulation

const auto data = physical(history);                           // the same data with units
const auto times = days(data.times());

const auto results = analyze(history);
const auto energy = results.total_energy();
const auto eccentricity = results.eccentricity(first, second);
```

**Calculate an orbit without a simulation**

```cpp
const auto speed = kilometers_per_second(circular_velocity(au(1), constants::solar_gm));
const auto period = days(orbital_period(au(1), constants::solar_gm));
std::println("{:.2f}, {:.2f}", speed, period);                 // 29.78 km/s, 365.26 day
```

The [units cheat sheet](https://github.com/daebecodin/astro-units#cheat-sheet) shows how to create, convert and print quantities.

**Save and reuse**

```cpp
const io::hdf5 file("binary.h5");                              // or io::csv("binary.csv"), io::fits("binary.fits")
file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2)}); // runs once, then reuses the file
const auto saved = file.read();                                // the whole run
auto next = make_sim(file.load(), adaptive::dopri54(days(1))); // the initial state, with another integrator
```

**Compare integrators**

```cpp
using enum integrator;
constexpr astro::methods methods{integrators{leapfrog, dopri54}, steps{0.1, 0.05}, tolerances{1e-6, 1e-9}};
const auto benchmarks = bench(presets::binary(), methods).run(20);
io::print(benchmarks);
```

**Plot**

```cpp
auto orbit = plots::trajectory::xy(history);                   // also xz, yz and xyz
orbit.animate().show({.playback = true});                      // with a play button and a slider
plots::trajectory::xy<units::kilometer>(history).show();       // choose the unit

const plots::measurements measured(history);
plots::figure::xy().line(measured.time(), measured.energy_error()).show();

const plots::comparison runs(history, saved);                  // two recorded runs
plots::matrix({runs.xy(), runs.energy_error()}).show();

const plots::comparison cost(benchmarks);                      // or a benchmark
plots::matrix({cost.error_vs_runtime(), cost.cost_vs_error()}).show();

plots::plotly::save(orbit, {.file = "orbit", .folder = "output"}); // output/orbit.png
```

The [plotting cheat sheet](https://github.com/daebecodin/astro-plot#cheat-sheet) lists everything else, such as colors, axes and layouts. For a window instead of the browser, include `plots/implot.h`, link `plots_gui` and call `plots::implot::show(orbit)`.

## Integrators

| `fixed` | `adaptive` |
|---|---|
| `euler` | `rkf45` |
| `euler_cromer` | `dopri54` |
| `leapfrog` | `rkf78` |
| `rk4` | `vern65` |
| `adams_bashforth` | `vern98` |
| `whfast` | `gr15` |

Every method takes a step `dt`. Adaptive methods start with it and also accept `rtol` and `atol`. If the step is the only setting, `fixed::rk4(days(1))` means the same as `fixed::rk4({.dt = days(1)})`.

`vern98` is a good first choice for smooth orbits, and `gr15` for very high accuracy.

## Files

`io::hdf5`, `io::csv` and `io::fits` have the same functions:

| Call | Effect |
|---|---|
| `file.run(sim, {.duration = years(2)})` | Runs a copy of `sim` straight into the file |
| `file.write(history)` | Saves a finished run |
| `file.read()` | Returns the whole run |
| `file.load()` | Returns the state to start another simulation from |
| `file.exists()` | Checks whether the file is there |

`file.run` does nothing if the file already holds the same finished run. If the file holds another run, it throws and leaves the file unchanged, unless you add `.overwrite = true`.

| Format | Good for |
|---|---|
| HDF5 | Large runs. The smallest and fastest |
| FITS | Astronomy programs such as TOPCAT and Astropy |
| CSV | Spreadsheets, pandas and your own initial conditions |

A CSV file with initial conditions has one line for each particle. Each column can name its unit:

```
id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
0,Sun,1,695700,0,0,0,0,0,0
1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
```

```cpp
const auto start = io::csv("solar_system.csv").load(units::astronomical); // converts every column
auto solar = make_sim(start, fixed::leapfrog(days(1)));
```

A CSV run keeps its settings in a second file, such as `orbit.run.csv`, so keep the two together. The [file format](https://daebecodin.github.io/astro/files/csv/) lists all columns and units.

## Install

These packages are not on ConanCenter. Create them once on each computer:

```sh
git clone https://github.com/daebecodin/astro-units ../astro-units
conan create ../astro-units --build=missing
conan create io/conan/csv-parser
```

Then build astro and run its tests:

```sh
conan build . --build=missing
ctest --preset conan-release --output-on-failure
```

Add an option to `conan build` for each extra part. Some need one more package first:

| Option | Adds | Create first |
|---|---|---|
| `-o '&:with_hdf5=True'` | `io::hdf5` | Nothing |
| `-o '&:with_fits=True'` | `io::fits`, with [EleFits](https://github.com/CNES/EleFits) | `conan create io/conan/elefits --build=missing` |
| `-o '&:with_plots=True'` | `plot.h` and the plotting [examples](examples) | astro-plot, as below |

```sh
git clone https://github.com/daebecodin/astro-plot ../astro-plot
conan create ../astro-plot/conan/implot3d --build=missing
conan create ../astro-plot --build=missing
```

EleFits is under the LGPL 3. Read the [license notes](https://daebecodin.github.io/astro/quickstart/installation/#fits) before you share a program that contains it.

To try one program without a build system, you only need the two repositories:

```sh
mkdir -p build
clang++ -std=c++23 -O2 -I. -I../astro-units/include examples/simulation.cpp -o build/simulation
./build/simulation
```

The [build guide](https://daebecodin.github.io/astro/quickstart/installation/) covers GCC, all options and the example programs.

## Use it in your project

Require the units in your own `conanfile.py`, and `astro-plot/0.1.0` as well if you plot:

```python
self.requires("astro-units/0.1.0")
```

Then add astro as a subdirectory:

```cmake
add_subdirectory(astro)
target_link_libraries(my_app PRIVATE astro)
```

| Target | Turn on with | What it gives you |
|---|---|---|
| `astro` | Always there | Simulations, measurements, benchmarks and printing |
| `astro_csv` | `set(ASTRO_CSV ON)` | `io::csv` |
| `astro_hdf5` | `set(ASTRO_HDF5 ON)` | `io::hdf5` |
| `astro_fits` | `set(ASTRO_FITS ON)` | `io::fits` |
| `astro_plots` | `set(ASTRO_PLOT ON)` | `plot.h`, drawn in the browser |

Set the switches before `add_subdirectory`. CSV, HDF5 and FITS also need their packages from astro's [conanfile.py](conanfile.py).

## Documentation

- [Build guide](https://daebecodin.github.io/astro/quickstart/installation/)
- [API guide](https://daebecodin.github.io/astro/api/)
- [Design](https://daebecodin.github.io/astro/internals/design/)
- [Presets](https://daebecodin.github.io/astro/api/presets/)
- [Planned work](https://daebecodin.github.io/astro/internals/roadmap/)

## License

[MIT](LICENSE), with two exceptions:

- The [Vern98 coefficients](core/ode/util/coefficients/vern_98.h) are under the MIT license of Mark M. Baum, which is at the top of the file.
- The [EleFits patch](io/conan/elefits/patches/astro.patch) changes EleFits, so it is under the LGPL 3 like EleFits itself.
