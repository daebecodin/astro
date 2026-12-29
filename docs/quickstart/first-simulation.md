# Your first simulation

This page simulates two stars, looks at the numbers and plays the orbit. The examples assume these lines:

```cpp
#include "astro.h"   // simulations
#include "io.h"      // printing and files
#include "plot.h"    // figures, needs astro-plot
using namespace astro;
```

## 1. Create the bodies

```cpp
const auto stars = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(.6)},
                                   {.semi_major_axis = au(2), .eccentricity = .4}, units::astronomical);
io::print(stars);
```

`units::astronomical` means that the simulation calculates in AU, solar masses and years. You can still enter every value
in the unit you like.

## 2. Choose an integrator

```cpp
auto sim = make_sim(stars, adaptive::vern98({.dt = days(1), .rtol = 1e-10}));
```

An integrator moves the bodies forward in small steps. `vern98` chooses the size of each step itself, so that the error
stays below the tolerance. [Integrators](../integrators/index.md) compares all twelve.

## 3. Run and record

```cpp
const auto history = sim.run(years(4.5), {.save = every(days(5))});
```

The result holds the position and velocity of every body, every five days.

## 4. Look at the numbers

```cpp
const auto data = physical(history);
const auto star = history.ids().front();
std::println("{:.2f}", au(data.position(0, star)));

const auto energy = analyze(history).total_energy();
```

`physical` gives the recording its units back. `analyze` calculates energies, momenta and orbits.

## 5. Watch it

```cpp
plots::trajectory::xy(history).animate().show({.playback = true});
```

[Binary star](../plots/binary.html){ .plot }
??? example "The program"

    ```cpp title="docs/examples/binary.cpp"
    --8<-- "docs/examples/binary.cpp"
    ```

The heavier star A moves on the smaller ellipse. Both are fastest where they are closest.
