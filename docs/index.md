# Welcome to astro

astro is a header-only **C++23** library for gravitational N-body simulations. Set up bodies with real units, integrate
their orbits, then measure, save and plot the result.

[The inner planets for two years](plots/inner_planets.html){ .plot }

*Turn the view with the mouse while it plays. The [program](examples/inner-planets.md) behind it is short.*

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

## Features

- **Units that are checked.** Adding a length to a time is a compile error. They come from [astro-units](https://daebecodin.github.io/astro-units/).
- **Twelve integrators.** Six with a fixed step and six that choose their step themselves.
- **Two gravity solvers.** Exact direct sums, vectorized for softened systems, and Barnes–Hut for many bodies.
- **Ready-made systems.** Binaries, planets with their moons and the whole Solar System.
- **Files you can reuse.** Save a run as HDF5, CSV or FITS, read it back or continue from it.
- **Measurements.** Energy, momentum and orbital elements, and how far they drift.
- **Benchmarks.** Compare the speed and the error of integrators.
- **Plots.** 2D and 3D orbits with playback, in the browser or a window. They come from [astro-plot](https://daebecodin.github.io/astro-plot/).

## Where to go next

| You want to | Read |
|---|---|
| Install astro | [Installation](quickstart/installation.md) |
| Run something now | [Your first simulation](quickstart/first-simulation.md) |
| Choose an integrator | [Integrators](integrators/index.md) |
| See a complete program | [Examples](examples/index.md) |
| See what it is made for | [Research](research/index.md) |

## Related projects

- [astro-units](https://daebecodin.github.io/astro-units/) holds the units. astro always needs it.
- [astro-plot](https://daebecodin.github.io/astro-plot/) draws the figures. It is optional.

## License

[MIT](https://github.com/daebecodin/astro/blob/main/LICENSE), with two exceptions:

- The [Vern98 coefficients](https://github.com/daebecodin/astro/blob/main/core/ode/util/coefficients/vern_98.h) are under the MIT license of Mark M. Baum, which is at the top of the file.
- The [EleFits patch](https://github.com/daebecodin/astro/blob/main/io/conan/elefits/patches/astro.patch) changes EleFits, so it is under the LGPL 3 like EleFits itself.
