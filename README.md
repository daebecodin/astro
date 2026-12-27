# Astro

Astro is a header-only C++23 library for gravitational N-body simulations, orbital dynamics, and numerical experiments.

## Features

- Direct Newtonian and Barnes–Hut gravity
- Fixed-step and adaptive integration
- Dimensionally checked physical quantities and normalized unit systems
- Cartesian and Keplerian initial conditions
- Binary, planetary, and Solar System presets
- Trajectory recording and optional HDF5 storage
- Orbital measurements and conservation diagnostics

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

auto sim = make_simulation<fixed::leapfrog>(stars, days(1));

const auto history = sim.record(years(2), {
    .save_interval = days(10),
    .velocities = true
});

const auto data = physical(history);
const auto results = analyze(history);

const auto times = days(data.times());
const auto energy = results.total_energy();
```

## Physical units

Astro checks dimensions at compile time. Use the same functions to create quantities and convert results between compatible units.

```cpp
const auto radius = au(1);
const auto mu = constants::solar_gm;

const auto speed = kilometers_per_second(circular_velocity(radius, mu));
const auto period = days(orbital_period(radius, mu));
```

Choose SI, astronomical, galactic, normalized, or custom units. Plain numbers use the simulation's selected units.

## Numerical integrators

| Fixed-step | Adaptive |
|---|---|
| Euler | RKF45 |
| Euler–Cromer | DOPRI54 |
| Leapfrog | RKF78 |
| RK4 | Vern65 |
| Adams–Bashforth | GR15 |
| WHFast | |

## Build and test

Use a C++23 compiler, CMake 3.23 or newer, and Conan 2 for the following commands.

```sh
conan build . --build=missing -s:h compiler.cppstd=23
ctest --preset conan-release --output-on-failure
```

To enable HDF5 storage, add `-o '&:with_hdf5=True'` to the Conan command.

## Documentation

- [Architecture and API guide](doc/architecture.md)
- [Astronomical presets](doc/presets.md)
- [Scientific plotting](doc/plotting.md)
- [Intended research](doc/research.md)
