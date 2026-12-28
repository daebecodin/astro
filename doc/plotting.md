# Standalone numerical plots

The plotting library draws ordinary numbers. Astro trajectories, measurements and
physical units reach it through adapters. The standalone project in `plot/` uses the top-level namespace `plots`. Its generic
headers and tests require no Astro, HDF5 or units headers. They do need the small
standard-library helpers in `common/`, so keep that folder beside `plot/`. The root build leaves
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
can hold series with a shared x axis or complete datasets with their own coordinates.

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
    auto fig = plots::figure::xy().line(time, energy);
    plots::show(fig);
}
```

This draws one figure titled **Energy vs Time**. Its axes read **Time (s)** and
**Energy (J)**. The legend lists **Kinetic**, **Potential** and **Total**.
All three curves share the same time buffer. Use `.animate(time, 8)` to reuse
it for playback as well. Each curve remains individually selectable by name
with `.focus("Kinetic", 2)`.

Each group needs a name and at least one member with a unique nonempty legend
name. A group of series requires equal sample counts and identical unit symbols.
It uses the common x series in the supplied order. Check that the measurements
were sampled at the same epochs before grouping. To add an independent reference,
chain `.line(time, reference)`. The group keeps its axis name.

For a single curve use `.line(time, kinetic)`. The final coordinate supplies
the legend name in both 2D and 3D. For raw arrays use `.line("Kinetic", t, k)`,
which copies the coordinates. Omit unit symbols for unscaled series. A unit symbol
describes the input and does not convert it.

`kinetic.name()` and `kinetic.unit()` return strings by reference.
`kinetic.values()` borrows a read-only span. Keep a series owner alive for its
lifetime. Pass a finished `std::vector<double>` with `std::move` to hand over its buffer
without copying the samples: `plots::series("Energy", std::move(values), "J")`.
Follow the [C++ programming principles](architecture.md#c-programming-principles)
when adding new storage or transformations.

## Reusable styles

Pass a reusable [style](../plot/config/style.h) as the last argument to a series,
line or scatter constructor. The final coordinate supplies the default style.
A dataset can override individual properties, and a figure can override them
again without changing the original. Numerical buffers stay shared.

```cpp
const double t[]{0, 1, 2}, a[]{2, 4, 3}, b[]{3, 2, 1};
const auto reference = plots::style()
    .color(plots::rgb(70, 90, 140))
    .width(2)
    .opacity(0.8f)
    .marker(plots::marker::down, 5)
    .marker_color(plots::black);

const plots::series time("Time", t, "s");
const plots::series ref("Reference", a, "J", reference);
const plots::series run("Run", b, "J", reference);
const auto energy = plots::group("Energy", {ref, run});
auto fig = plots::figure::xy().line(time, energy);
```

Both curves have black downward triangles. Omit the unit for dimensionless
data, as in `plots::series("Mercury", eccentricity, reference)`. For a single
curve, `.line(time, run, reference)` also accepts the style directly. Use
`.style(overrides)` to change the last item or group after adding it.
To keep each group member's original color, apply a style that only sets width,
opacity or marker properties. A fixed stroke color replaces an earlier scalar
mapping. A separate marker color overrides the mapping for markers only.

### Stroke presets and marker controls

```cpp
const auto observations = plots::style()
    .color(plots::black)
    .pattern(plots::pattern::dashed)
    .width(2)
    .marker(plots::marker::diamond, 5)
    .marker_fill(plots::white)
    .marker_edge(plots::black)
    .marker_width(1.5f)
    .marker_opacity(.9f)
    .marker_every(10)
    .marker_offset(2);
```

Pass this style as the final argument of a line to draw a dashed black curve
with white diamonds at samples 2, 12, 22 and so on. Indices start at zero.
The stroke still connects every sample. The same style on a scatter dataset
draws just the diamonds.

Choose a [preset](../plot/config/pattern.h) with `.pattern(plots::pattern::dashed)`.
The API accepts only the enum. The renderer measures distances in projected
pixels, including on logarithmic axes and rotated 3D views. Phase continues
across vertices and resets at a nonfinite projected point.

| Preset | Appearance |
|---|---|
| `solid` | Continuous stroke (default) |
| `none` | Suppress the stroke, leaving configured markers |
| `dashed`, `short_dash`, `long_dash` | Standard, shorter or longer dashes |
| `dotted` | Repeated short marks |
| `dashdot`, `dashdotdot` | A dash followed by one or two dots |
| `dense_dash`, `dense_dot` | Narrower gaps |
| `loose_dash`, `loose_dot` | Wider gaps |

Choose a [marker](../plot/config/marker.h) in either dimension.

- Closed shapes include `circle`, `square`, `diamond`, `up`, `down`, `left`,
  `right`, `star`, `pentagon` and `hexagon`. The alias `triangle` means `up`.
- Open shapes include `cross`, `plus`, `asterisk`, `vertical` and `horizontal`.
  These use the edge color and have no interior.
- `none` suppresses all markers, including animated endpoints.
- `.marker_size(r)` sets radius in pixels (default 4). `.marker_width(w)`
  sets outline thickness independently of the stroke width. Both require
  positive finite values.
- `.marker_color(c)` sets both fill and edge. Use `.marker_fill(c)` and
  `.marker_edge(c)` separately to override either. `.hollow()` suppresses
  fill until `.hollow(false)`, `.marker_fill(c)` or `.marker_color(c)`.
- `.opacity(a)` sets overall opacity. `.marker_opacity(a)` overrides it
  for markers. Both accept values from 0 (transparent) to 1 (opaque).
- `.marker_every(n)` requires a positive integer. `.marker_offset(i)`
  requires a nonnegative integer. The selection uses the original sample
  indices during playback. A starting index past the playhead draws no markers.
- By default an animated line shows one circle at its current endpoint,
  inheriting the line color or the scalar color at that sample. Explicit
  marker shapes or sampling controls switch to historical markers. Setting
  the marker size or color alone keeps the single endpoint.

All 3D markers use ImPlot3D's native box clipping and depth sorting. The
local Conan patch adds the star, pentagon, hexagon and vertical and horizontal
ticks to that renderer. Marker size stays in screen pixels as the view rotates.
In 2D, the three additional polygons use the same drawing code as the legend.

The legend shows each dataset's stroke and marker. Click a row to toggle
visibility in that pane. Hidden entries are crossed out. Scroll long
lists and hover a clipped label to see the full name. Very small cells
hide the legend to preserve drawing space.

## Independently sampled lines and scatter

Each integrator can produce a different number of benchmark results. Construct
each [line](../plot/primitives/line.h) with its own coordinates, then group the lines.

```cpp
const double error_a[]{1e-8, 1e-6, 1e-4}, seconds_a[]{8, 2, 0.5};
const double error_b[]{1e-9, 1e-5}, seconds_b[]{10, 1};
const auto dark = plots::style().color(plots::black)
    .pattern(plots::pattern::dashed).marker(plots::marker::down, 5);
const auto light = plots::style().color(plots::gray)
    .pattern(plots::pattern::solid).marker(plots::marker::diamond, 5).hollow();

const plots::line a("Method A", error_a, seconds_a, dark);
const plots::line b("Method B", error_b, seconds_b, light);
const auto methods = plots::group("Integrators", {a, b});
auto fig = plots::figure::xy().line(methods).loglog()
    .xlabel("Relative energy error").ylabel("Runtime (s)");
```

The group name identifies the collection. It does not replace a physical axis
label. Each member has a separate legend entry. A group contains one kind of
dataset in one dimension. To mix lines and [scatter](../plot/primitives/scatter.h), add
them separately to the figure. For example, `.line(a).scatter("Samples",
error_b, seconds_b, light)` draws a line and a set of points.

The compiler infers 2D or 3D from the coordinates. You can write
`auto orbit = plots::line("Earth", x, y, z, dark)` and
`auto cloud = plots::scatter("Bodies", x, y, z, light).color_by(speed)`.
Pass them to `plots::figure::xyz().line(orbit).scatter(cloud)`. Raw coordinates
are copied once. Named series reuse their buffers and retain axis metadata.

Each scalar mapping needs one value per point. For unequal sample counts, set
`.color_by()` on each dataset individually. Playback still requires a common
schedule. A rejected group leaves the original figure unchanged.

## Scatter, RGB and color bars

Use `scatter` with the same arguments as `line`, including a 2D group.
The last coordinate supplies the default color and legend name. A series can
carry its default color into any number of figures.

```cpp
const double xs[]{1, 0, -1}, ys[]{0, 1, 0}, v[]{28, 32, 30};
const plots::series x("X", xs, "au");
const auto y = plots::series("Y", ys, "au").color(plots::rgb(255, 120, 40));
const plots::series speed("Speed", v, "km/s");

auto orbit = plots::figure::xy()
    .line(x, y)
    .scatter("Samples", xs, ys).marker(plots::marker::diamond, 5)
    .color_by(speed).colormap(plots::viridis).clim(25, 35).colorbar()
    .equal();
plots::show(orbit);
```

The path is orange. The diamonds show speed using the **Speed (km/s)** scale.
Use distinct legend names for overlaid items. RGB channels are integers from
0 through 255. Named colors include `plots::blue`, `plots::orange` and `plots::cyan`.

- `.color(plots::red)` or `.color_by(speed)` styles the last line, scatter or
  entire group in this figure. The last color choice wins. Each mapped series
  must have one finite scalar per point and share the same unit label.
- `.marker(shape, radius)` sets the radius in pixels and marks every visible
  sample. By default scatter shows circles and an animated line marks
  only its current endpoint.
- `.colormap()`, `.clim()` and `.colorbar()` configure the whole figure.
  Limits default to the extrema across all mapped samples, including future
  frames. Constant data gets a small interval around the value. Outliers
  use the nearest end of the palette. The bar appears only with mapped data
  and hides when the pane is too narrow.
- Both dimensions use the same ImPlot sampler. The default is `plots::viridis`.
  See [colormaps](#colormaps-and-per-point-styling) for the other presets.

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

## Figures and matrices

Use `auto` to keep the builder type while adding curves. The compiler checks
that `figure::xy()` gets two coordinates and `figure::xyz()` gets three, for
both raw and named inputs. The builder checks array lengths at runtime.
Storing a finished builder as `plots::figure` preserves the plotted data and
exposes the read-only figure interface for display and mixed grids.

A **figure** is one graph. Add lines or scatter points to overlay measurements.
A **matrix** arranges figures in a window. Each figure occupies a **pane**.
The renderer handles pane sizing and placement internally.

```cpp
auto dashboard = plots::matrix({trajectory, eccentricity, inclination});
plots::show(dashboard);
```

With three figures, the first fills the left two thirds and the other two
stack on the right. Other flat lists use a near-square grid in reading order.
Adding a figure to a flat list recalculates the arrangement.

To choose the rows, put each row in braces. Rows have equal height. Figures
within each row divide its width evenly.

```cpp
auto dashboard = plots::matrix({
    {trajectory},
    {eccentricity, inclination},
    {energy, momentum, runtime}
}).spacing(8);
```

For a fixed grid, specify the rows and columns. The following leaves one
empty cell at the bottom right. Use `.at(row, column)` or `[row, column]` for zero-based lookup.

```cpp
auto dashboard = plots::matrix(2, 2);
dashboard.add(trajectory).add(eccentricity).add(inclination);
```

The same constructor accepts a vector as its last argument. A fixed grid
rejects additions beyond its capacity. Adding to a nested layout extends
the last row. A matrix must contain a figure before it can be displayed.

### Shared axes and legends

```cpp
auto evolution = plots::matrix({
    {eccentricity},
    {inclination}
}).sharex().legend();
```

- `.sharex()` and `.sharey()` link the corresponding 2D axis across the
  matrix. Pan or zoom one graph to navigate the others. The initial range
  covers all samples, including future animation frames. An explicit limit
  locks that axis across the linked figures. 3D cameras stay independent.
- Linked axes require compatible unit labels, scales and explicit limits.
  Endpoint focus and equal aspect set their own ranges and cannot be combined
  with linked 2D axes.
- `.legend()` displays a single legend. A click toggles every series with
  the same label. Its first occurrence supplies the swatch. Reuse a style
  for each body to keep its appearance consistent across figures.
- `.spacing(pixels)` sets both horizontal and vertical gaps.

### Display and playback

```cpp
#include "render.h"

int main()
{
    const double t[]{0, 1, 3, 4};
    const double x[]{1, 0, -1, 0};
    const double y[]{0, 1, 0, -1};

    auto path = plots::figure::xy().title("Path")
        .line("A", x, y).animate(t, 8).focus("A", 2);
    auto curve = plots::figure::xyz().title("Space and time")
        .line("A", x, y, t).animate(t, 8);

    plots::show(plots::matrix({path, curve}));
}
```

Use `plots::show(path)` to open one figure. Call on the main thread. The standalone
host owns an SDL3 window and renderer and blocks until closed. An existing host with ImGui, ImPlot and ImPlot3D
contexts can retain a `plots::playback` and call `draw()` inside an ImGui window.

### Interaction signatures

- `animate(times, seconds = 10)` plays the stored sequence
  over the requested wall duration. Pass a span or named dataset. Timestamps must be finite and strictly increasing.
  Every plotted series in the figure uses that schedule. The matrix shares elapsed playback
  seconds. Use matching time domains and durations to synchronize scientific epochs.
- `focus(label, radius)` selects one existing
  line when building the figure. The view follows its current endpoint with a
  half-width in axis units. A static plot uses its last sample. Coordinates stay
  in the original frame.
- `void playback::draw()` advances animated data automatically. Pass
  `{.playback = true}` to display play, pause and seek controls. The default
  hover shows the current endpoint. The connected overlay inspects all visible samples.
- `matrix(rows, columns, figures)` places figures from left to right, then
  top to bottom. Figures share immutable coordinate buffers.
- `layout[row, column]` borrows a figure from a named matrix, like
  `layout.at(row, column)`. Both throw `std::out_of_range` for an empty cell.

### 3D view controls

Pass a `plots::view` in degrees to set the initial orientation. Both angles must
be finite. The default is 22.5° elevation and −45° azimuth.

```cpp
auto orbit = plots::figure::xyz({.elevation = 30, .azimuth = 45});
auto standard = plots::figure::xyz();
```

Each pane keeps its own live angles, even when two panes show the same figure.
Rotation leaves the XYZ samples and the figure’s `initial_view()` unchanged.

| Input over a 3D pane | Effect |
|---|---|
| Left / Right | Decrease / increase azimuth |
| Up / Down | Increase / decrease elevation |
| Right-button drag | Rotate from the current orientation |
| Two-finger press and drag | Rotate when the trackpad sends a secondary click |
| Wheel or two-finger scroll | Zoom the unlocked axes |
| R or double right-click | Restore the initial orientation and refit unlocked axes |

Hold an arrow key for continuous rotation. Active controls and text editors
keep keyboard input. Manual zoom pauses automatic fitting for that pane while
playback continues. Reset resumes automatic fitting for animated figures and
figures using `.fit()`. Explicit limits and the radius set by `.focus()` stay fixed.

### Annotations

Use `annotate(x, y, text, style)` or `annotate(x, y, z, text, style)` for a
fixed data coordinate. The style is optional. Pass a reusable
[`plots::annotation`](../plot/primitives/annotation.h) to mark the same event in multiple
figures or restrict when it appears.

```cpp
const auto event = plots::text_style()
    .color(plots::white).size(14).opacity(.9f)
    .offset(15, -20).background(plots::black).border(plots::red).arrow();

const auto encounter = plots::annotation(2.5, -0.48, "Close encounter", event)
    .from(2.5).until(4.0);

auto energy_plot = plots::figure::xy()
    .line(time, energy)
    .annotate(encounter)
    .annotate(6.2, -0.51, "Ejection", event)
    .animate(time);

auto orbit = plots::figure::xyz()
    .line("Orbit", x, y, z)
    .annotate(1, 0, 0, "Periapsis", event);
```

- Coordinates follow XYZ order and use the same units as the axes. Each must
  be finite and positive on logarithmic axes. Labels do not change fitting,
  legend entries, series styling or the playback sample count.
- Either time bound can be omitted. Both are inclusive and use the clock series'
  units. At playback fraction `f`, the scientific time is
  `lerp(first, last, clamp(f, 0, 1))`, including between samples. Static figures
  show all annotations regardless of time bounds.
- [Text styles](../plot/config/text_style.h) inherit the host text color and size by
  default. Opacity applies to the whole annotation. Offsets are screen pixels
  from the anchor to the nearest box edge. The default is 10 right and 10 up.
  Zero centers the box along that axis. An arrow points back to the anchor
  when the offset is nonzero.
- Text stays upright by default and draws over geometry. The renderer clips to each pane
  and checks explicit axis limits and endpoint focus. ImPlot3D 0.5 does not
  expose live axis ranges, so a point outside a manually zoomed or auto-fitted
  3D box can still show its label if it projects inside the pane.

### Reference lines, scales and numeric ticks

```cpp
const auto stroke = plots::style().color(plots::orange).pattern(plots::pattern::dashed);
const auto threshold = plots::hline(.5, "Equilibrium", stroke).legend();
auto fig = plots::figure::xy()
    .line("Virial ratio", t, q)
    .hline(threshold).vline(4, "Collapse", stroke)
    .xticks({0, 4, 8}, {"Start", "Collapse", "End"})
    .yformat(plots::format::scientific, 3)
    .xbounds(0, 8).xzoom(.1, 8).fity();
```

- `.hline(y)` and `.vline(x)` span the visible plot behind the data and do
  not affect fitting. Both accept a label, a style, or both. Use a named
  reusable guide with `.legend()` to opt into the legend.
- `.box_scale(x, y, z)` changes 3D box proportions. Values must be positive.
  `.equal()` controls the physical scale of the axes separately.
- `.symlogx()` accepts negative values and zero. Both backends transform
  with `2 asinh(x/2)`. Patterned lines interpolate in transformed space.
- `.xticks(positions, labels, keep)` accepts strictly increasing values, optional
  labels and an optional flag to keep the automatic ticks. `.xformat(mode, digits)`
  accepts `plots::format::general`, `fixed` or `scientific` with precision 0–17.
  General uses significant digits. Fixed and scientific use decimal places.
- `.xbounds(lo, hi)` limits navigation. `.xzoom(min, max)` limits the visible
  span. `.invertx()` flips direction. `.fitx(false)` disables automatic fitting
  on that axis. Explicit limits, focus and shared axes take precedence.
  All these axis calls have corresponding Y and, on 3D figures, Z forms.

### Configuration, legends and themes

```cpp
const auto key = plots::legend().position(plots::position::bottom_left)
    .horizontal().padding(6).spacing(8).size(14).interactive().highlight();
fig.legend(key).grid();
constexpr plots::theme midnight{.window = {12, 15, 22}, .plot = {17, 20, 27}};
plots::show(fig, {.interface = true, .overlay = false, .theme = midnight});
```

The [session configuration](../plot/config/config.h) works with `show(figure, config)`,
`show(matrix, config)` and embedded `playback(matrix, config)`. The settings
apply only while drawing that session. Explicit pane grid and legend settings
override their window defaults. Use `matrix.legend(key)` for one shared legend.
Positions cover the corners, edge centers and center. Legends support
`.background(rgb)`, `.border(rgb)`, and hover highlighting of the entry.
Use `.legend(false)` to hide an individual legend.

| Config fields | Effect |
|---|---|
| `grid`, `legend`, `title`, `labels`, `ticks`, `tick_labels` | Choose visible decorations |
| `mouse_coordinates`, `menus`, `input` | Control native coordinate readout, context menus and interaction |
| `pan`, `zoom`, `rotation` | Enable navigation gestures |
| `clip` | 3D box clipping and 2D marker-edge clipping |
| `canvas` | Hide decorations, native menus and coordinate readout |
| `theme` | Defaults to `plots::theme::dark`. Supply another named RGB aggregate to reuse a preset. |
| `font` | Optional font file for the standalone SDL host. Embedded drawing uses the host font. |

The theme includes plot, axis, text, legend, control and tooltip colors,
an eight-color series cycle, padding, spacing, border thickness and rounding.
Series colors and explicit point overrides take precedence over the cycle.
The SDL window owns its background. An embedded plot leaves its enclosing
window under host control.

### Colormaps and per-point styling

```cpp
auto stars = plots::scatter("Stars", x, y, z)
    .color_by(temperature).size_by(mass, 2, 9);
auto cloud = plots::figure::xyz().scatter(stars)
    .colormap(plots::cividis, true).logcolor()
    .colorbar(plots::format::scientific, 2);
```

The optional second colormap argument reverses the palette. `.logcolor()`
requires positive scalar samples and limits. The color bar reports original
values. The available presets are:

- Continuous backend palettes — `viridis`, `plasma`, `grayscale`, `spectral`,
  `rdbu`, `hot`, `twilight`.
- Nine-stop approximations — `inferno`, `magma`, `coolwarm`, `cividis`,
  `turbo`, `blues`, `reds`, `greens`.
- Categorical — `deep`, `pastel`, `paired`.

Use `.points({.colors = ..., .fills = ..., .edges = ..., .sizes = ..., .opacity = ...})`
on a dataset or the last figure item/group. Each supplied vector must match
the sample count. Explicit point colors override the sampled palette.
Point opacity multiplies the corresponding line or marker opacity.
`.size_by(series, min, max)` maps the field linearly to pixel radii and
uses their midpoint for a constant field. Call it after `.points()` to retain
other overrides. Set a marker on a line to display sizes along the whole line.

### Research interface and connected tooltip

| Configuration | Settings panel | Playback controls when animated | Connected tooltip |
|---|---|---|---|
| `{}` | Off | Off | Off |
| `{.playback = true}` | Off | On | Off |
| `{.overlay = true}` | Off | Off | On |
| `{.interface = true}` | On | On | On |
| `{.interface = true, .playback = false, .overlay = false}` | On | Off | Off |

**Settings** selects a pane and edits the session's axes, camera, datasets,
legend, palette and appearance. **Reset** restores the constructed settings
and navigation. Playback time is independent. The overlay draws a line to
the closest projected sample in the hovered pane and reports its series,
index, coordinates, units and available timestamp. It skips hidden series and
future samples. The search is linear in the visible samples in that pane.
The same 3D depth limitation described under annotations applies to picking.

### Rotated text and reference planes

`.angle(degrees)` on `plots::text_style` rotates an annotation counterclockwise
around the end of its offset. Plain text uses the selected font's glyphs.

```cpp
auto plane = plots::style().color(plots::blue).opacity(.15f);
auto orbit = plots::figure::xyz().line("Orbit", x, y, z).xyplane(0, plane);
```

`.xyplane(z)`, `.xzplane(y)` and `.yzplane(x)` draw translucent 3D quads
with native depth sorting. They span explicit axis limits or the dataset
extent and follow the endpoint focus box when enabled. Zooming does not
extend a plane beyond those bounds. Planes do not affect fitting.

### Plotting TODOs

- [ ] Accept already configured solver instances in `astro::bench`. Define how to reset solver state and preserve controller settings between trials.
- [ ] Equation rendering, including Greek symbols, subscripts, superscripts,
  fractions and roots. Evaluate full LaTeX support separately.
- [ ] Custom overlays beyond the built-in nearest-point connector.
- [ ] Additional named theme presets once their colors have been chosen.
- [ ] Buffered HDF5 playback and comparisons across saved runs.
- [ ] Live unit switching and selection across panes, including linked 3D cameras.
- [ ] Dedicated particle rendering, snapshots and bounded trails.
- [ ] Persist benchmark wall traces and reproducibility metadata separately from trajectories.
- [ ] Advanced research diagnostics, including phase drift and body-count scaling.
- [ ] Additional numeric export formats and vector graphics.
- [ ] Shaded regions and uncertainty bands.
- [ ] Error bars.
- [ ] Histograms and distributions.
- [ ] Heatmaps and density plots.

### Figures to add

- **From data Astro already records** — particle snapshots, coordinate and velocity
  histories, pair separation with the closest approach, phase space such as x–vx,
  energy against angular momentum, step-size histograms, and markers for periapsis
  and apoapsis.
- **Clusters** — virial ratio, half-mass and Lagrangian radii, density and velocity
  dispersion profiles, and distributions of speed, binding energy and eccentricity.
- **Planets** — semi-major axis against eccentricity or inclination, period ratios,
  resonance angles, sky-plane positions, line-of-sight velocity and transit times.
- **Stability** — Poincaré sections, power spectra and escape-time maps. A MEGNO map
  needs variational equations first.
- **Restricted three-body problem** — effective potential, Lagrange points,
  zero-velocity curves and drift of the Jacobi constant.
- **Solvers** — phase and period error, runtime and memory against body count, and
  Barnes–Hut force error against the opening angle.
- **3D** — force and velocity arrows, potential surfaces and octree cells.
- **SPH** — density, pressure and temperature fields, once Astro has a fluid model.

### Later interaction extensions

These signatures are proposals and do not exist yet.

```cpp
// Future methods on playback, with zero-based cells in reading order.
void focus(std::size_t cell, std::string_view label, double radius);
void clear_focus(std::size_t cell);
void seek(double elapsed_seconds);
```

Runtime focus would change the selected series index and axis bounds. It must
leave the stored measurements and the solver untouched.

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
local ImPlot3D recipe on first setup and whenever the recipe or its
[marker patch](../plot/conan/implot3d/patches/extended-markers.patch) changes.
It verifies the release archive digest, applies the patch and installs the
library, header and license. Rerun the install and configure steps below to
switch an existing build to the patched package. The other packages come from ConanCenter.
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

Clang 23 needs no extra linker setting. With the macOS LLVM 20 profile, linking a
plotting program never finishes, because that profile enables link-time
optimization. Add `-DCMAKE_EXE_LINKER_FLAGS_RELEASE="-fuse-ld=lld -Wl,--lto-O1"`
to the GUI configure command to use the bundled LLVM linker at a lower level.

For the root Conan build, enable `-o '&:with_plots=True'` after creating the
ImPlot3D recipe. This enables `ASTRO_PLOT` and `PLOTS_GUI`. Both default to off.
Run plotting tests separately through the standalone project.

The private [SDL renderer](../plot/backend/sdl_renderer.cpp) handles window creation,
events, display scaling, presentation and shutdown. [window.cpp](../plot/backend/window.cpp)
owns the GUI contexts and event loop. [render.cpp](../plot/backend/render.cpp) draws
the matrix and controls in an existing ImGui frame. SDL types stay out of the public API.
CTest uses SDL's dummy video driver. Run the following command in a desktop session
to exercise the native driver with two self-closing windows.

```sh
./build/plots-sdl/tests/plots_tests --gtest_filter='SDLWindow.*'
```

### API references

Consult the [SDL installation guide](https://github.com/libsdl-org/SDL/blob/main/INSTALL.md)
and [ImPlot3D explorer](https://pthom.github.io/imgui_explorer/?lib=implot3d).
Check signatures against the installed headers before adopting them.

## Astro integration boundary

`astro` remains the simulation namespace. Unit descriptors and scale systems use
`::units` with a compatibility alias at `astro::units`. Existing quantity factories
such as `astro::au(2)` keep their names. The unit layer still uses Astro math.

### Recorded trajectory projections

Enable `ASTRO_PLOT` in the root build and link `astro_plots` for the
[trajectory adapter](../plot/adapters/trajectory.h). It does not require a GUI.
The root [plot.h](../plot.h) exposes rendering and Astro adapters together.
For a window, also enable `PLOTS_GUI` and link `plots_gui`. For file input, enable `ASTRO_HDF5` and link `astro_hdf5`.

```cpp
#include "astro.h"
#include "plot.h"

auto sim = astro::make_sim<astro::fixed::leapfrog>(astro::presets::binary(), .01);
auto history = sim.run(6.3);
auto dashboard = plots::matrix({
    plots::trajectory::xy(history),
    plots::trajectory::xz(history),
    plots::trajectory::yz(history),
    plots::trajectory::xyz(history, {.elevation = 30, .azimuth = 45})
});
```

Use the same calls with an open `io::hdf5_reader<double>` from
`io/hdf5/hdf5_reader.h`. Each call materializes the selected projection for all
recorded bodies and frames, one path at a time. No solver is invoked. The figure
owns its samples and remains valid after the reader or history is destroyed.
The adapter uses equal axes and the stored coordinate frame. By default it preserves
available length labels without converting values. Missing or ambiguous names
fall back to particle IDs. Projections remain static until you call `.animate()`.
A trajectory figure inherits its recorded times and units. A single frame stays
static. Use `dashboard.animate()` to share one clock across panes with matching
epochs and time units. Use `.animate(time, seconds)` to supply an explicit clock
for numerical figures or a matrix.

The numerical builder copies double spans into owned buffers. A new adapter should
use recorded time grids, project or convert data once, check narrowing, preserve gaps,
and keep the original measurements for analysis. Put Astro dependencies in a separate
adapter target. Keep gravity, orbital equations, conservation calculations and
benchmark timing out of the generic renderer.

## Astro runs and benchmarks

Link `astro_plots` for the adapters, `plots_gui` for windows and PNG rendering,
and `astro_hdf5` for HDF5. Run and benchmark code only needs `astro`.

### Record once

```cpp
#include "astro.h"
#include "plot.h"

using namespace astro;

auto stars = presets::binary();
auto source = make_system(stars);
auto sim = make_sim<fixed::leapfrog>(source, .01);
auto run = sim.run(20, {.save=every(.05), .diagnostics={.save_every=2}});
plots::measurements data(run);
auto energy = plots::figure::xy().line(data.time(), data.total_energy());
auto drift = plots::figure::xy().line(data.time(), data.center_of_mass_drift());
auto momentum = plots::figure::xy().line(data.time(), data.linear_momentum());
auto dashboard = plots::matrix({{energy}, {drift}, {momentum}}).sharex();
plots::show(dashboard);
```

`make_system` consumes the batch. Independent simulations can share the immutable
source. `sim.run` starts at the current epoch, ends exactly at the requested time and returns
an owning trajectory with all bodies and velocities by default. Use
`sim.report(io::console{}).run(20)` for console output.
Set `.save_velocities=false` for positions alone. Coordinate storage alone costs about six
scalars per body per frame with velocities. For large runs consider streaming to disk.

### Comparing recorded simulations

```cpp
plots::comparison compare(lf, dp);
auto paths = compare.xy();
auto drift = compare.energy_error();
plots::matrix({paths, drift}).interface().show();
```

Pass any number of trajectory variables, a stable range of trajectories, or use
`plots::comparison compare;` and `compare.add("Leapfrog", lf).add("DOPRI54", dp);`.
Keep the borrowed recordings alive and unchanged while constructing figures.
Overlay plots retain independent sample grids in compatible units. Synchronized
trajectory playback needs matching epochs. Timestamps match for display when they differ
only by single-precision roundoff, and by at most a tenth of the local sample spacing.
`compare.reference(lf).position_error()`
and `compare.velocity_error()` plot the maximum error over matching particle IDs at
each common epoch. Mismatched grids are rejected. No interpolation is performed.

Figures and matrices both support `.show()` for a plain window and
`.interface().show()` for the research interface. Use
`plots::display(paths).interface().overlay(false).show()` for explicit overrides.
All forms use the same renderer.

### Recorded measurements

`plots::measurements` and `plots::trajectory::frame` borrow a history. Keep it alive
and unchanged. Figures own their projected samples. Energy is evaluated lazily,
including the softened pair potential. The signed error is (E − E₀) / |E₀|.
A missing start or zero denominator prevents a run-relative measurement.
Momentum and angular momentum errors are absolute drift magnitudes. Center drift
subtracts the expected inertial motion. Use `plots::diagnostics(run)` for the
separate diagnostic clock, step sizes and cumulative counts.

### Frames and units

```cpp
namespace path = plots::trajectory;
auto primary = run.ids()[0];
auto relative = path::frame(run, primary);
auto centered = path::frame(run, path::origin::center_of_mass);
auto fig = path::xyz(relative).animate();
auto [time, a, e, inclination, node, periapsis, anomaly, period] =
    plots::orbit(run, primary, run.ids()[1]);
```

`origin::barycentric` follows the initial center with its initial constant velocity.
`origin::center_of_mass` recomputes the center at each frame. Both require all bodies.
With physical references, use `path::xy<units::kilometer>(run)` or
`path::xyz<units::au>(relative)`. Numerical histories without scales reject conversion.
Orbital angles are in radians. Bound true anomaly wraps at 2π and uses the reference
axis for circular orbits. Undefined nodes, periapsides, periods and parabolic axes
are represented by gaps.

### Benchmark registration

```cpp
#include "astro.h"
#include "plot.h"

using namespace astro;
using enum astro::integrator;

const auto binary = presets::binary();
constexpr astro::methods methods{
    integrators{leapfrog, rk4, dopri54},
    steps{.125, .0625},
    tolerances{tolerance{1e-6, 1e-9}, tolerance{1e-8, 1e-11}}
};

astro::bench benchmark(binary, methods, {.trials=5, .warmup=1, .save_interval=.125});
benchmark.reference<fixed::rk4>(1./1024);
const auto results = benchmark.run(20);
const plots::comparison compare(results);
auto dashboard = plots::matrix({
    {compare.energy_vs_runtime(), compare.error_vs_runtime()},
    {compare.error_vs_time(), compare.cost_vs_error()}
});
auto errors = plots::figure::xy().line(compare.time(), compare.energy_error());
auto cost = plots::figure::xy().scatter(compare.runtime(), compare.peak_energy_error());
```

`astro::bench` registers the solver settings. `benchmark.run(20)` advances each
setting for 20 simulation time units. `plots::comparison` owns the projected data
and never runs a solver. Each convenience method returns an editable figure.
The raw series remain available for custom figures. The common `save_interval`
controls the recorded sample grid independently of integration steps.

Use `astro::bench benchmark(binary, methods);` for the default trial options.
A named particle batch is copied once so it remains reusable. A temporary or
`std::move(binary)` on a non-const batch transfers ownership. Pass an existing system to reuse its
gravity settings. The optional reference solution above requires a common
sampling interval.

The arrays own their entries and infer their sizes at compile time. The example
runs eight configurations. Fixed methods use each step once and adaptive methods
use every initial step and tolerance pair. A scalar in `tolerances` changes only
relative tolerance. The pair order is relative then absolute. Omitting the whole
array preserves solver defaults. For a physical system use typed steps and durations.

For individual settings the same registration path supports a builder. Leave out the
tolerances to use the solver's defaults, as in `selection.against<adaptive::dopri54>(steps{.1, .05})`.

```cpp
bench selection(source);
selection.against<fixed::leapfrog>(steps{.1, .05})
         .against<adaptive::dopri54>(.05, {.rtol=1e-8, .atol=1e-11});
auto rows = selection.run(20);
```

Trials rotate method order and start from fresh state. Timings use a monotonic
clock and exclude setup, energy analysis, plotting and file output. Exact endpoint
handling can shorten the final fixed step. Prefer durations divisible by every
fixed step. Each result retains trials, median, interquartile range, solver
metadata and diagnostics. Failed rows have no runtime ranking. Inspect
`compare.failures()` before plotting. Zero initial energy leaves relative metrics
undefined and preserves absolute peak change.

A separate profiling pass records elapsed wall seconds before copying selected
accepted states. Times include earlier profiling overhead. `save_every` sets
the trace cadence. An optional `save_interval` also records a physical grid
for error statistics and reference comparisons. Choose a sufficiently resolved
grid and verify convergence of any numerical reference independently.
`run.position_error()` and `run.velocity_error()` on each adapted run report the
largest Euclidean difference among bodies at each grid time.

```cpp
auto elapsed = plots::figure::xy();
for (const auto& row : compare)
    elapsed.line(row.elapsed(), row.total_energy()).tooltip(row.epochs());
plots::show(elapsed, {.overlay=true});
```

Use `row.time()` with `row.sampled_energy()` or `row.energy_error()`.
`compare.time()` requires a common sample grid. Each elapsed trace has its own
timestamps. `.tooltip(series)` adds one extra value per sample to the overlay.

### Files and applications

```cpp
#include "io/hdf5.h"

const io::hdf5 file("binary.h5");
file.write(run);
auto restored = file.read();
io::hdf5("next.h5").run(sim, {.duration = 20, .sampling = {.save = astro::every(.05)}});
plots::save(dashboard, "conservation.png", "output", {.width=1920, .height=1080});
```

HDF5 accepts filesystem paths, strings and literals. Output defaults to refusing
overwrites. `file.run()` integrates a copy of the simulation. A full read
restores recorded metadata. `plots::measurements(reader)` owns a full read and can
outlive the HDF5 reader. Typed length projections can read each path directly.
PNG export uses an SDL software surface without a
window and replaces an existing image at that path. The output directory is
created if missing. A bare filename gains the PNG suffix. Set `.transparent=true`
or `.fraction=.5` for transparency or a playback position. The default is the
final frame. Export outside an active ImGui host.

The headless [simulation example](../examples/simulation.cpp) builds as
`astro_simulation` without plotting dependencies. It reports one physical year
of integration and prints the first recorded frame.

With `ASTRO_PLOT` and `PLOTS_GUI` enabled, build the following [examples](../examples).

- `astro_binary` displays a positions-only recording with `plots::trajectory::xy(history).show()`.
- `astro_viewer` shows an inclined binary with a shared XY and XYZ playback clock.
- `astro_hdf5_viewer` requires `ASTRO_HDF5`. It writes a binary trajectory to
  `binary.h5` on the first run. The [HDF5 example](../examples/hdf5.cpp) uses
  `file.run(...)` to run Leapfrog once and reuse its file, and
  `make_sim(file.load(), method)` to start DOPRI54 from its initial state. The dashboard
  compares orbits and energy errors.
- `astro_figure_eight` compares Leapfrog and DOPRI54 over two million years
  with a shared reporting configuration and a 1,000-year sampling interval.
- `astro_bench` displays the binary benchmark. Horizontal intervals show the
  middle half of trial runtimes. Diamonds identify nondominated settings.
- `astro_export` saves a planar trajectory to `output/binary.png` without
  opening a window.
