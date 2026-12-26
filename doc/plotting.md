# Standalone numerical plots

Build and test ordinary numerical plots first. Add Astro trajectories, measurements and
physical units through adapters after the numerical renderer works independently.
The standalone project in `plot/` uses the top-level namespace `plots`. Its public
headers and tests require no Astro, HDF5 or units headers. The root build leaves
`ASTRO_PLOT` off by default. Enabling it adds the plotting targets without linking
them to Astro. The GUI is a separate opt-in.

## Read a plot like an equation

For y = f(x), pass the independent coordinate first. Use `(x, y)` for 2D and
`(x, y, z)` for 3D. For example, `line("Energy error", runtime, error)` places
elapsed wall seconds on x and energy error on y. Parametric paths preserve
sample order even when x repeats or decreases.

## Series and groups

A [series](../plot/data/series.h) owns one sequence of numbers, a name and an
optional unit symbol. Copies share immutable numerical storage. A [group](../plot/data/group.h)
names a set of series that belong on the same vertical axis.

```cpp
#include "render.h"

int main()
{
    const double t[]{0, 1, 3};
    const double k[]{2, 3, 2};
    const double u[]{-5, -6, -5};
    const double e[]{-3, -3, -3};

    const plots::series time("Time", t, "s");
    const plots::series kinetic("Kinetic", k, "J");
    const plots::series potential("Potential", u, "J");
    const plots::series total("Total", e, "J");

    auto energy = plots::group("Energy", {kinetic, potential, total});
    auto fig = plots::figure::d2().line(time, energy);
    plots::show(fig);
}
```

This draws one figure titled **Energy vs Time**. Its axes read **Time (s)** and
**Energy (J)**. The legend lists **Kinetic**, **Potential** and **Total**.
All three curves share the same time buffer. Use `.animate(time, 8)` to reuse
it for playback as well. Each curve remains individually selectable by name
with `.focus("Kinetic", 2)`.

Each group needs a name and at least one member. Members must have unique
nonempty legend names, equal sample counts and identical unit symbols. A 2D
group uses the common x series in the supplied order. Check that the measurements
were sampled at the same epochs before grouping. To add an independent reference,
chain `.line(time, reference)`. The group keeps its axis name.

For a single curve use `.line(time, kinetic)`. The final coordinate supplies
the legend name in both 2D and 3D. For raw arrays use `.line("Kinetic", t, k)`,
which copies the coordinates. Omit unit symbols for unscaled series. A unit symbol
describes the input and does not convert it.

`kinetic.name()` and `kinetic.unit()` return strings by reference.
`kinetic.values()` borrows a read-only span. Keep a series owner alive for its
lifetime. Follow the [C++ programming principles](architecture.md#c-programming-principles)
when adding new storage or transformations.

## Axis configuration

- `.title()`, `.xlabel()`, `.ylabel()` and `.zlabel()` accept explicit text.
  These overrides win whether called before or after adding curves. A named 2D
  plot derives its title from the quantity names. A named 3D plot lists x, y and z.
- Axes inherit names and units. Different ungrouped names on one axis fall
  back to the common unit, then X, Y or Z if no unit is available. Convert
  conflicting unit labels before plotting.
- `.xlim(lo, hi)`, `.ylim(lo, hi)` and `.zlim(lo, hi)` set finite, increasing
  bounds. `.fit()` fits visible samples on unconstrained axes. Animation fits
  automatically. Endpoint focus takes priority over ordinary limits.
- `.equal()` requests equal spatial scale. Use it for Cartesian trajectories.
- `.logx()`, `.logy()` and `.logz()` select base-10 scales. `.loglog()` applies
  both 2D scales. Log axes require finite positive samples and bounds. Equal
  scaling and additive focus radii require linear axes. Z controls require 3D.

## Figures and panes

Use `auto` to keep the builder type while adding curves. The compiler checks
that `figure::d2()` gets two coordinates and `figure::d3()` gets three, for
both raw and named inputs. The builder checks array lengths at runtime.
Storing a finished builder as `plots::figure` preserves the plotted data and
exposes the read-only figure interface for display and mixed grids.

A **figure** is one graph. Add lines to a figure to overlay measurements on its axes.
A **pane** arranges figures in a grid with independent axes. Pass one figure per cell
in reading order, left to right and top to bottom. A benchmark suite runs solvers and
collects data. Its charts use the same pane as any other figures.

```cpp
#include "render.h"

int main()
{
    const double t[]{0, 1, 3, 4};
    const double x[]{1, 0, -1, 0};
    const double y[]{0, 1, 0, -1};

    auto path = plots::figure::d2().title("Path")
        .line("A", x, y).animate(t, 8).focus("A", 2);
    auto curve = plots::figure::d3().title("Space and time")
        .line("A", x, y, t).animate(t, 8);

    plots::show(plots::pane::grid(1, 2, {path, curve}));
}
```

Use `plots::show(path)` to open one figure. Call on the main thread. The standalone
host owns an SDL3 window and renderer and blocks until closed. An existing host with ImGui, ImPlot and ImPlot3D
contexts can retain a `plots::playback` and call `draw()` inside an ImGui window.

### Interaction signatures

- `animate(times, seconds = 10)` plays the stored sequence
  over the requested wall duration. Pass a span or named dataset. Timestamps must be finite and strictly increasing.
  Every line in the figure uses that schedule. The pane shares elapsed playback
  seconds. Use matching time domains and durations to synchronize scientific epochs.
- `focus(label, radius)` selects one existing
  line when building the figure. The view follows its current endpoint with a
  half-width in axis units. A static plot uses its last sample. Coordinates stay
  in the original frame.
- `void playback::draw()` draws the grid with play, pause and seek controls for
  animated data. Hover the current endpoint for its label, coordinates and available
  timestamp. The legend identifies lines. There is no separate inspector.
- `static pane grid(std::size_t rows, std::size_t columns, std::vector<figure> figures)`
  validates a complete rectangular layout. Figures share immutable coordinate buffers.

### Later interaction extensions

These are proposed signatures only. Keep the additional behavior in the interaction
implementation when needed. No live selection or camera switching is required for
the first release.

```cpp
// Future methods on playback, with zero-based cells in reading order.
void focus(std::size_t cell, std::string_view label, double radius);
void clear_focus(std::size_t cell);
void seek(double elapsed_seconds);
```

Runtime focus would change the selected series index and axis bounds. A future
Astro adapter should map stable body IDs to unique series labels. A focus change
must leave the stored measurements and the solver untouched.

## Build independently

The numerical tests require C++23, CMake and GoogleTest. From the project root run

```sh
cmake -S plot -B build/plots-headless -DBUILD_TESTING=ON -DPLOTS_GUI=OFF
cmake --build build/plots-headless --parallel
ctest --test-dir build/plots-headless --output-on-failure
```

### SDL3 window and Conan dependencies

The optional standalone GUI uses Conan 2 with SDL 3.4.16, Dear ImGui 1.92.9b,
ImPlot 1.1 and ImPlot3D 0.5. ImPlot pins this Dear ImGui release. Build the
local ImPlot3D recipe once per Conan cache. It checks the release archive digest
and installs the library, header and license. The other packages come from ConanCenter.
Use a C++23 profile and a single-configuration build.

```sh
conan create plot/conan/implot3d --build=missing
conan install plot -of build/plots-sdl --build=missing
source build/plots-sdl/conanbuild.sh
cmake -S plot -B build/plots-sdl -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_TOOLCHAIN_FILE="$PWD/build/plots-sdl/conan_toolchain.cmake" \
    -DPLOTS_GUI=ON -DBUILD_TESTING=ON
cmake --build build/plots-sdl --parallel
ctest --test-dir build/plots-sdl --output-on-failure
./build/plots-sdl/tests/plots_example
```

The macOS LLVM 20 profile used here enables link-time optimization. For that
profile, add `-DCMAKE_EXE_LINKER_FLAGS_RELEASE="-fuse-ld=lld -Wl,--lto-O1"` to
the GUI configure command to use the bundled LLVM linker. Other profiles can use
their default linker.

For the root Conan build, enable `-o '&:with_plots=True'` after creating the
ImPlot3D recipe. This enables `ASTRO_PLOT` and `PLOTS_GUI`. Both default to off.
Run plotting tests separately through the standalone project.

The private [SDL renderer](../plot/backend/sdl_renderer.cpp) handles window creation,
events, display scaling, presentation and shutdown. [window.cpp](../plot/backend/window.cpp)
owns the GUI contexts and event loop. [render.cpp](../plot/backend/render.cpp) draws
the pane and controls in an existing ImGui frame. SDL types stay out of the public API.
CTest uses SDL's dummy video driver. Run the following command in a desktop session
to exercise the native driver with two self-closing windows.

```sh
./build/plots-sdl/tests/plots_tests --gtest_filter='SDLWindow.*'
```

### API references

Consult the [SDL installation guide](https://github.com/libsdl-org/SDL/blob/main/INSTALL.md)
and [ImPlot3D explorer](https://pthom.github.io/imgui_explorer/?lib=implot3d).
Use the read-only checkouts under `~/gh-clones/` for API design. Compare
`implot/implot_demo.cpp` for series, `implot_demos/demos/filter.cpp` for linked
scientific views and `implot3d/implot3d_demo.cpp` for 3D primitives. Check signatures
against the installed headers before adopting them. The demos are examples only
and builds require no local reference checkouts.

## Astro integration boundary

`astro` remains the simulation namespace. Unit descriptors and scale systems use
`::units` with a compatibility alias at `astro::units`. Existing quantity factories
such as `astro::au(2)` keep their names. The unit layer still uses Astro math.

The numerical builder copies double spans into owned buffers. Future adapters should
use recorded time grids, project or convert data once, check narrowing, preserve gaps,
and keep the original measurements for analysis. Put Astro dependencies in a separate
adapter target. Keep gravity, orbital equations, conservation calculations and
benchmark timing out of the generic renderer.
