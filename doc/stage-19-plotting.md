# Astro Stage 19 — Simulation runs, scientific plotting and integrator comparisons

## Handoff for the next chat

Work in `/path/to/astro`. This plan was checked against commit `261d23f`. Read the current files and local instructions before editing. The user has approved the three workflows below, optional console output and the use of ImPlot for 2D and ImPlot3D for 3D. This document is a plan. The rendering code, `sim.run()`, benchmarks and plot functions still need implementation.

**Start with Stage 19.1.** Show the proposed public API, implementation outline, design decisions and tests for the first checkpoint. Respect the user's approval workflow. Do not reopen approved decisions. Wait for an explicit implementation request before editing. Do not commit or push unless requested. Keep the README short. Detailed guides belong in the documentation site.

The goal is to run a gravitational system and see useful figures without writing recording, conversion, analysis or GUI boilerplate. Advanced users retain direct access to every layer. Keep C++23, existing namespaces, structured bindings, checked conversions, lazy views, and the current structure-of-arrays storage. Keep GUI libraries optional.

## Approved user workflows

Each example starts from a fresh simulation. These are target APIs. The present library supports the setup and `record` calls.

```cpp
#include "astro.h"
#include "plot/plot.h"

using namespace astro;

int main()
{
    auto stars = presets::binary(
        {.name = "A", .mass = solar_masses(1)},
        {.name = "B", .mass = solar_masses(1)},
        {.semi_major_axis = au(2)},
        units::astronomical
    );

    auto sim = make_simulation<fixed::leapfrog>(std::move(stars), hours(6));
    auto run = sim.run(years(5));

    plot::system(run);
    plot::energy(run);
    plot::momentum(run);
}
```

**Configured run with console output**

```cpp
auto run = sim.run(years(5), {
    .save_interval = days(2),
    .console = true
});

plot::system(run);
```

**One-call convenience**

```cpp
plot::system(sim, years(5));
```

**Explicit recording**

```cpp
auto history = sim.record(years(5), {
    .save_interval = days(2),
    .velocities = true
});

plot::system(history);
plot::energy(history);
```

Calling a duration overload advances the supplied simulation once from its current epoch. A second such call advances another interval. Calling a plot with an existing run or history must never advance the solver. Prefer the reusable run workflow for multiple figures. A plot redraw, zoom, resize or change of units must never run the simulation again.

## What already works

Read these files in order. Paths are relative to the repository root.

| Source | Why it matters |
|---|---|
| [astro.h](../astro.h), [README](../README.md), [binary preset](../core/presets/binary.h) | Public aliases, working setup, physical and normalized binaries |
| [Simulation](../core/simulation/simulation.h), [implementation](../core/simulation/simulation.tpp) | Factories, epoch, reset, accepted-step callback, recording lifecycle, shared systems |
| [Recorder](../core/simulation/recording/recorder.h), [implementation](../core/simulation/recording/recorder.tpp), [sampler](../core/simulation/recording/time_sampler.h) | Output cadence, selected particles, interpolation and segment continuity |
| [Metadata](../core/simulation/recording/metadata.h), [diagnostics](../core/simulation/recording/diagnostics.h) | Physical references, labels, solver settings and cumulative counters |
| [Trajectory](../core/simulation/trajectory/trajectory.h), [chunks](../core/simulation/trajectory/chunk.h) | Stable IDs, per-axis mdspan indexing, frames and lazy paths |
| [Physical history](../core/simulation/views/physical_trajectory.h), [diagnostics view](../core/simulation/views/physical_diagnostics.h), [unit ranges](../core/units/quantity/quantity_range.h) | Existing physical restoration, lazy conversions, value, si and collect |
| [Analysis view](../core/analysis/analysis_view.h), [physical projections](../core/analysis/physical.h), [measurements](../core/analysis/system/measurements.tpp), [orbital measurements](../core/analysis/orbit/orbital.tpp), [conservation](../core/analysis/system/conservation.h) | Reusable numerical and physical calculations, optional orbital values, reference frame conventions |
| [Solvers](../core/ode/ode.h), [architecture](architecture.md), [HDF5 reader](../core/io/hdf5/hdf5_reader.h) | Method restrictions, existing persistence and sampling semantics |
| [View tests](../tests/core/simulation/views/test_views.cpp), [analysis tests](../tests/core/analysis/orbit/test_orbital.cpp), [test targets](../tests/CMakeLists.txt) | Regression cases and existing build organization |

The library already accepts typed steps, durations, output intervals, absolute sample times, particle selections and physical initial conditions. The simulation factory copies lvalues and consumes explicit rvalues. Existing `make_system(bodies)` transfers the batch. For comparisons, construct one immutable shared system and create independent solvers from it.

The default `presets::binary()` uses numerical normalized units, equal masses, separation 1 and period 2π. It must plot successfully without physical references. The example above deliberately supplies astronomical references so years and AU are meaningful.

## Stage 19.1 — Run and reporting contract

The following implementation choices are recommendations to review.

1. Start with `sim.run(span, run_options = {})` returning the existing owning trajectory. Use the same time resolution, validation, recorder and solver path as `record`. Add a result wrapper only if additional ownership or profiling data requires one. Retain all existing recording and streaming overloads.
2. Keep `run_options` aggregate-initializable with the approved field order. Map the shared fields into `record_options` in one place. Avoid inheritance that breaks designated initializers. Forward explicit intervals, times, selections, diagnostics and endpoint flags. Keep console settings out of the recorder's physical metadata.
3. The default reusable run must include all bodies, initial state and velocities so energy and momentum work immediately. Existing `record_options::velocities` defaults to false. Preserve that behavior for `record`. A one-call position-only plot can skip velocities. Warn about memory for large jobs. Estimate coordinate storage as frames × selected bodies × (3 or 6) × sizeof(real), plus timestamps and metadata. Never silently decimate scientific data.
4. Default console output to off. With `.console = true`, emit one summary per run with method, system size, gravity, units, start/end, duration, recorded frames, accepted steps, rejected attempts when available, force evaluations and elapsed wall time. Use an injectable stream or callback for testing. Avoid per-step logging. Report interruption honestly. Keep printing separate from timed integration and GUI rendering.
5. Preserve exception safety, signed epochs, reset semantics and existing sampler rules. Reject invalid inputs before stepping. Tests must compare `run` with equivalently configured `record`, including nonzero epochs, custom units, numerical systems, diagnostics, missing velocities and silence by default.

## Stage 19.2 — Plot architecture and ownership

Suggested structure. Add files only as needed.

```text
core/simulation/             run options and shared execution
core/analysis/               scientific reductions and derived observables
benchmarks/                  headless comparison runner and result records
plot/
    plot.h                    optional public entry point
    figure.h                  plot specifications, axes and series
    options.h                 presentation and display units
    data/                     typed adapters, selections and display buffers
    scientific/               system, energy, momentum, orbit, diagnostics, comparison
    backend/                  Dear ImGui host, ImPlot and ImPlot3D rendering
tests/plot/                   headless data tests and optional rendering smoke tests
```

- Add an opt-in CMake target such as `astro_plot` behind `ASTRO_PLOT=OFF`. Keep `astro.h`, the existing `astro` target, solvers, units, analysis and HDF5 independent of GUI dependencies. Run headless builds without installations of ImGui, ImPlot or ImPlot3D.
- Verify compatible pinned versions and licenses before choosing dependencies. Propose a macOS-capable window/input and renderer pair and an explicit context lifetime. Do not assume that an ImGui renderer or platform backend is already present. Keep any platform-specific source inside the optional target.
- Decide window behavior explicitly. Recommended first implementation: standalone calls display a blocking window until closed, then return. Repeated calls display sequentially. Offer a separate figure/session API for simultaneously visible panels and embedding in an existing ImGui loop. Keep the approved short calls functional without a hidden final `show()` requirement.
- The standalone host owns its contexts and tears them down in reverse order. Embedded mode borrows the caller's contexts. Begin/end each successful plot correctly. Never launch another event loop inside a host frame. No GUI calls from solver threads.
- Keep a backend-neutral data layer. A series carries a stable ID, label, dimensions, units, reference frame, axes, validity gaps and data ownership. Cache prepared data per source revision and display settings. Do not retain a borrowed view after the source dies. For a temporary one-call run, retain ownership until rendering completes. A persistent figure must own buffers or share a lifetime-safe source.
- A trajectory stores separate coordinate arrays per chunk. Use structured bindings and existing mdspan views where appropriate. Avoid assumptions of contiguous data across chunks. Preserve frame order and ID mapping. Reuse dense renderer buffers across frames. Keep core precision, convert once at the renderer boundary, check count narrowing and use local origins for large coordinates.
- Support line, scatter, shaded bands, histograms, heatmaps, error bars and linked subplots in 2D. Use line, scatter, surface, triangle, quad and mesh primitives in 3D. Build arrows, trails and geometry from supported primitives. Treat volume rendering and isosurface extraction as separate work. Verify the selected versions against [ImPlot](https://github.com/epezent/implot), [ImPlot3D](https://github.com/brenocq/implot3d) and [Dear ImGui backends](https://github.com/ocornut/imgui/tree/master/backends).

## Stage 19.3 — Data contract

For physical sources, use `physical(history)`, `analyze(history)`, compatible unit factories and `value(...)` at the display boundary. For numerical sources use `history.path(id)`, raw frames and `analysis::` functions. Never infer scales from labels. Reject a physical unit request on an unscaled system with an actionable error. Use the units library for conversion and symbols. No duplicate plotting conversion table.

- Default spatial view to XY with equal physical scale. Offer XZ, YZ, independent projections, XYZ and explicitly named origin choices. Distinguish inertial coordinates, initial barycentric frame, moving center of mass and primary-relative positions. Transform velocities consistently. Identify the reference body and frame in labels.
- Map colors to particle IDs across panels. Use recorded names when available and an ID fallback for empty or duplicate names. Mark start, current and final positions with distinguishable symbols. Plot tracers but do not give them mass in weighted reductions.
- Use actual saved timestamps, including irregular grids. Diagnostics have independent timestamps. Never zip unrelated arrays by index. Do not extrapolate missing samples. Treat missing velocity, mass, reference, or full-system coverage as a specific data limitation. Offer position-only plots when possible.
- Full-system energy and momentum require complete matching body metadata and velocities. Do not present a selection as the full system. Reuse the existing softened potential calculation. Exact pairwise energy can dominate large runs even with Barnes–Hut integration. Calculate once per requested sample, off the render loop.
- Treat undefined conic quantities as gaps. Plot angular series in radians or degrees with a documented wrap/unwrap policy. Handle circular, coplanar, parabolic, escaping and collision cases explicitly. Preserve optional values through analysis.
- For long series use display-only level of detail. Preserve extrema, boundaries, close approaches and gaps. Compute errors and statistics from the original data. Show sampled versus total counts. A full HDF5 read can recover physical references. Existing partial reads omit run metadata. Supply verified reader metadata separately or restrict the result to supported numerical plots.

## Plot inventory

This is the intended catalog, not a claim of current rendering support. **First** marks the first usable release. **Next** uses existing data or straightforward reductions. **Research** needs additional science, controlled experiments or instrumentation. **Future** requires physics or data Astro does not yet supply. Function names beyond the approved calls are proposals.

### ImPlot 2D

| Priority | Figure | Axes and series |
|---|---|---|
| First | System orbits | XY, XZ or YZ tracks, start/end markers, body legend, optional barycenter |
| First | Energy | Simulation time vs kinetic, potential and total energy |
| First | Linear momentum | Time vs Px, Py, Pz and magnitude, with a separate drift panel |
| First | Integrator energy vs runtime | Measured wall seconds vs total energy for each method, with a linked error panel |
| First | Work–precision | Median elapsed seconds vs peak relative energy error at fixed final simulation time |
| Next | Orbit around a selected primary | Relative projected path, reference at origin, periapsis and apoapsis markers when defined |
| Next | Snapshot and playback | Particle scatter at a selected frame, trails and synchronized time cursor |
| Next | Coordinate histories | Time vs x, y, z and radius, one body or selection |
| Next | Velocity histories | Time vs vx, vy, vz, speed, radial speed and tangential speed |
| Next | Separation and encounters | Time vs pair separation, closest sampled approach, thresholds and encounter times |
| Next | Barycenter | Center-of-mass position and velocity, residual from inertial center motion |
| Next | Angular momentum | Time vs Lx, Ly, Lz, magnitude, drift and direction change |
| Next | Energy conservation | Signed and absolute energy changes, relative error when defined, drift envelope |
| Next | Momentum conservation | Linear and angular momentum drift magnitudes and component residuals |
| Next | Pair invariants | Specific orbital energy, specific angular momentum and eccentricity vector components |
| Next | Orbital elements | Linked panels for a, e, i, Ω, ω, true anomaly, period and semi-latus rectum |
| Next | Orbital extrema | Periapsis, apoapsis, period ratios and changing closest approach |
| Next | Phase space | x–vx, y–vy, z–vz, radius–radial velocity and energy–angular momentum |
| Next | Solver behavior | Time vs actual accepted timestep, cumulative evaluations, rejections and accepted steps |
| Next | Solver efficiency | Step-size histogram, evaluations per accepted step, rejection fraction by interval |
| Research | Acceleration and forces | Component and magnitude histories from a verified force evaluation, with solver and softening identified |
| Research | Virial state | Time vs 2K/abs(U), virial residual and fitted equilibrium trends with assumptions labeled |
| Research | Cluster structure | Radial density, enclosed mass, circular speed, velocity dispersion, anisotropy, half-mass and Lagrangian radii |
| Research | Population distributions | Speed, mass, binding energy, eccentricity and inclination histograms with binning and weighting |
| Research | Projected structure | Number and surface-mass density maps, radial profiles and projected velocity moments |
| Research | Planetary dynamics | a–e and a–i scatter, period-ratio evolution, resonance angles and libration amplitude |
| Research | Chaos and stability | Poincaré sections, frequency drift, survival or escape-time maps and MEGNO after variational support |
| Research | Frequency analysis | Power spectra, orbital frequencies, secular precession and beats with sampling/window information |
| Research | Rotating-frame dynamics | Effective-potential contours, Lagrange points, zero-velocity curves and Jacobi drift for the circular restricted problem |
| Research | Observable projections | Sky-plane astrometry, line-of-sight velocity and transit timing under explicit observer geometry |
| Research | Numerical benchmarking | All comparison panels specified below, including convergence, scaling and error distributions |
| Future | SPH fields | Density, pressure, temperature, specific internal energy, smoothing length, Mach number and velocity slices |
| Future | SPH validation | Shock profiles against a reference, kernel and neighbor statistics, mass/energy budgets, accretion rate and disk surface density |

### ImPlot3D

| Priority | Figure | Geometry and meaning |
|---|---|---|
| First | System trajectories | XYZ lines, body markers and optional center of mass with equal spatial aspect |
| Next | Snapshot and playback | XYZ scatter, time scrubber, selectable particles, fading or bounded trails |
| Next | Relative orbits | Primary-centered or barycentric tracks with optional reference plane and nodes |
| Next | Orbital geometry | Inclined osculating conics, apsidal line, angular momentum normal and eccentricity direction |
| Next | Time-colored trajectories | Color encodes simulation time, speed or another named scalar with a unit-aware legend |
| Next | Space–time tracks | Two spatial axes and time on the third axis, explicitly labeled as a space–time diagram |
| Next | Velocity space | vx–vy–vz paths or scatter and the distribution of velocity directions |
| Next | Phase portraits | Selected triples such as x–y–vx, r–radial speed–time and a–e–i |
| Next | Conservation vectors | Angular momentum tip path, linear momentum residual and center-of-mass drift trajectory |
| Research | Force and velocity fields | Sampled vector glyphs drawn with line segments or meshes, length scale and origin stated |
| Research | Potential landscape | x–y surface with potential on z, reference plane, equipotentials and restricted-problem overlays |
| Research | Cluster and disk structure | Mass-scaled point clouds, shell surfaces, local density coloring, warp and thickness |
| Research | Close encounters | Local-frame tracks, closest-approach markers and encounter geometry |
| Research | Tree diagnostics | Octree cell outlines, centers of mass and accepted/opened cells for a selected target |
| Research | Parameter sweeps | Cost or error surface over two controls, stability surfaces, runtime–error–particle-count scatter |
| Future | SPH visualization | Colored particle clouds, sampled field surfaces, density isosurfaces and velocity glyphs after reconstruction |

Use 2D as the default for comparing scalar histories. Offer 3D when the third coordinate carries physical information. Keep identical physical quantities on shared axes and separate incompatible dimensions. Preserve signed values on linear axes and use log axes only for strictly positive data.

## Integrator comparisons — required scientific figures

Treat this as a headless experiment that produces reusable data. The GUI renders stored results. Do not start timing from a render callback. Use the six fixed methods in `core/ode/ode.h` (Euler, Euler–Cromer, Leapfrog, RK4, Adams–Bashforth, WHFast) and five adaptive methods (RKF45, DOPRI54, RKF78, Vern65, GR15) where their assumptions hold. Spell the actual aliases as `fixed::euler`, `fixed::euler_cromer`, `fixed::leapfrog`, `fixed::rk4`, `fixed::adams_bashforth`, `fixed::whfast`, `adaptive::rkf45`, `adaptive::dopri54`, `adaptive::rkf78`, `adaptive::vern65` and `adaptive::gr15`. Do not pass a single tolerance or controller configuration indiscriminately to every method.

### Three different questions about energy

| Figure | Horizontal | Vertical | Interpretation |
|---|---|---|---|
| Energy vs simulated time | Physical time or completed orbital periods | K, U, E and signed error in separate panels | Where did physical or numerical changes occur? |
| **Energy vs elapsed runtime** | Cumulative monotonic wall-clock seconds from run start | Total energy in a common unit, one line per integrator | How much wall time had elapsed at each measured energy? |
| **Energy error vs runtime** | Median wall seconds for a complete fixed-duration run | Peak absolute relative energy error, one point per setting | Which settings meet a target accuracy at the lowest measured cost? |

For the second figure, include an initial point at zero, a horizontal initial-energy reference, synchronized hover text with simulated time, per-method endpoint markers and a companion signed-error panel. Methods at the same wall time may be at different physical epochs. Mark equal simulated milestones if useful. Never manufacture a wall-time history by spreading a final elapsed time across saved frames.

For the third figure, use positive log scales where valid, median markers and spread bars across repeated trials. Annotate timestep or tolerances, connect only settings from the same method and case in sweep order, identify nondominated points and show failures explicitly. Treat zero errors separately. Do not award a win for stopping early.

### Timing protocol

1. Create a reproducible benchmark specification with initial conditions or seed, particle order, reference scales, precision, gravity method, softening, opening criterion, epoch, target duration, sampling policy, solver setting, controller, compiler flags, hardware, threads and commit. Keep these fixed except for the declared sweep variable.
2. Start with the normalized equal binary for an analytic test. Add the physical binary for unit equivalence, an eccentric two-body case for periapsis resolution, a hierarchical planetary case, a close approach and a seeded many-body case. Verify method applicability, positive primary mass and ordering for Jacobi coordinates. Include multistep startup work. Do not compare different force approximations as if they were different integrators.
3. Build optimized binaries, warm up, interleave or randomize method order, use independent fresh simulations and repeat settings at least five times when practical. Report median and interquartile range, trial counts and failures. Use `std::chrono::steady_clock`. Record wall seconds separately from simulation time, CPU time and timestep.
4. Instrument two passes. **Timed solve** measures the solver to a common final epoch without UI, console, HDF5 or per-sample energy computations. **Profiled trace** records cumulative wall time at selected accepted endpoints with synchronized states. Measure the same declared work for every method. Capture timestamps before copying a sample, account for prior recording overhead, and label inclusive time honestly. If pausing around recording, measure and document timer overhead. For short simulations batch repetitions.
5. Reuse the accepted-step hook in `core/simulation/simulation.tpp`. Keep profiling opt-in. A suggested trace row contains method, setting, trial, accepted step, simulated epoch, elapsed wall seconds, timestep, evaluations, rejected attempts and a state/sample key. Use stored states to evaluate energy after timing. Keep only selected checkpoints for large runs and record peak memory. Never compute exact all-pairs energy inside a timed force step.
6. Preserve actual endpoint behavior. Use an integer number of steps for fixed-step comparisons where possible. Check the final epoch, actual last step, and startup/restart policy. A fixed recording interval can produce cubic Hermite interpolated frames in Astro. These are useful for common-grid comparisons but have no independently observed solver runtime. Keep accepted-state and interpolated-state errors distinct. Report sampling density for every peak metric.
7. Evaluate accuracy on an agreed physical grid or analytic reference and match completion criteria between passes. Report timeout, singularity, overflow, nonfinite output, unsupported settings and incomplete integrations separately. Store sufficient metadata to reproduce the run and regenerate figures without integration. Persist timing data separately or through a versioned optional schema. Existing HDF5 histories do not contain wall-clock traces.

### Definitions and additional comparison panels

For a closed gravitational system, use Astro's kinetic and softened pair potential calculations. Use one inertial reference frame and the same body set throughout. Let E₀ be the energy at the initial epoch and ΔE = E(t) − E₀. Require the initial state for a run-start comparison. If it is missing, explicitly label the first saved frame as the baseline.

- Signed relative energy change is ΔE / |E₀|. Peak relative energy error is max |ΔE| / |E₀| over the stated sample set. Also report final error, RMS and a signed drift slope per orbit. If E₀ is zero or too small for a stable ratio, use absolute change with units or an explicitly defined characteristic energy. Never divide by a silent epsilon.
- Distinguish a bounded oscillation from secular drift. A solver can have small energy error yet significant orbital phase error. Compare phase and state accuracy independently.
- Plot position and velocity errors against both simulated time and runtime. Prefer analytic two-body states when available. Otherwise verify convergence of an independent high-accuracy reference on a short trusted interval. Use consistent coordinates and weight conventions. Avoid treating one numerical method as exact.
- Plot unwrapped phase error, period error, periapsis passage time and apsidal precession error per orbit. Exclude undefined angles and distinguish physical precession from numerical drift.
- Plot momentum drift norms, angular momentum drift norms and center residual |R(t) − R₀ − V₀(t − t₀)|. Use absolute errors if initial momentum or angular momentum vanishes.
- Plot fixed-step convergence against step size, adaptive accuracy against tolerance, and errors against force evaluations. Fit observed orders only over a justified convergence region. Include the roundoff floor and avoid comparing tolerance directly to a dimensional timestep.
- Plot simulated periods per wall second, accepted and rejected steps, rejection fraction, evaluations per accepted step, timestep vs orbital phase and runtime distributions by method. Distinguish cumulative counters from differences.
- Plot wall time and memory vs body count, direct vs Barnes–Hut force error vs opening criterion, and end-to-end recording or HDF5 cost in separate experiments. Use matched snapshots and a direct reference for force comparisons. Consider phase-space or ensemble statistics once chaotic trajectories diverge.

For future stability maps, [REBOUND's MEGNO example](https://rebound.hanno-rein.de/ipython_examples/Megno/) is a useful scientific reference. Variational equations and the chaos estimator need an independent design and validation before adding a MEGNO label. A survival map alone is a different observable.

## Delivery sequence and acceptance checks

| Checkpoint | Deliverable | Acceptance |
|---|---|---|
| 19.1 | Run API and optional console summary | Both approved run forms work, default energy and momentum work, silent by default, no repeated integration |
| 19.2 | Optional plotting target and window host | GUI-off build remains independent. Open, resize, close and reopen a plot without leaks or duplicate contexts |
| 19.3 | Headless data adapters and first 2D system plot | Both binaries render, equal axes, stable names and colors, unit changes preserve geometry, no extra solve |
| 19.4 | Energy, momentum and linked time panels | Three plots from one run, independently validated values, actionable errors for incomplete records |
| 19.5 | ImPlot3D system view | Inclined binary, rotation, pan, zoom, synchronized camera and frame selection, no artificial flattening |
| 19.6 | Benchmark runner and energy comparison figures | Real monotonic timings, identical physical horizon, reproducible sweeps, error and cost panels, failed runs visible |
| 19.7 | Orbital, conservation and solver diagnostics | Gaps, irregular samples, reordered selections, center motion, optional periods, diagnostics on their own time axis |
| 19.8 | Interaction, export and saved runs | Linked plots, selected IDs, legend visibility, display units, screenshots and numeric exports, HDF5 replay |
| Later | Research and SPH plots | Add in small groups after each prerequisite calculation is scientifically verified |

### Test cases to retain

- Default numerical binary at epoch zero has x coordinates −0.5 and +0.5, opposite y velocities of magnitude 0.5, separation 1, total energy −0.125, net momentum zero and period 2π. Use tolerances appropriate to the integrator after evolution.
- For two equal solar masses at 2 AU separation, the barycentric radii start at 1 AU. Validate the period using the combined GM. A projection must not distort the relative scale.
- Confirm that changing display units changes values and labels together and leaves the original state untouched. Reject time on a length axis at compile time where practical. Test numerical-only, normalized physical, SI, astronomical and custom references.
- Test the first, last and chunk-boundary frames, reordered particle IDs, empty selections, duplicate names, absent velocities, metadata-free histories, irregular outputs, partial HDF5 reads, zero initial energy and unbound orbits. A missing observable must not silently become zero.
- Check run counters before and after plotting. Renderers must not mutate a simulation or history. Verify borrowing and temporary ownership under sanitizers. Verify that idle redraws do not rebuild every sample or repeat energy analysis.
- Benchmark tests should check shapes, monotonicity, timestamps, complete horizons and analytic accuracy. Avoid hard-coded machine-specific runtime rankings. Keep performance tests separate from correctness tests.

### Baseline commands

Run from the repository root with C++23, CMake and GoogleTest available. Configure HDF5 separately with HighFive 3 if available. Add GUI checks after the optional target exists.

```sh
cmake -S . -B build/stage19 -DBUILD_TESTING=ON -DASTRO_HDF5=OFF
cmake --build build/stage19 --parallel
ctest --test-dir build/stage19 --output-on-failure
```

The previous Stage 18B verification reported 546 default and 621 HDF5-enabled tests. Recheck the current baseline before changing anything. Never treat a prior count as a substitute for running the current suite.

## First response requested from the next chat

Read the current simulation, recording, trajectory and analysis interfaces. Show a compact Stage 19.1 proposal for `sim.run()`, the console summary and data requirements of the three approved plots. Explain ownership, default velocity storage and how one execution supplies all three figures. Identify only genuinely unresolved decisions. Keep the GUI and benchmark work separate from the first implementation checkpoint.

## Copy-ready prompt for a new chat

```text
We are working in /path/to/astro. Read doc/stage-19-plotting.md in full
and inspect the current code before proposing changes. Stage 18B is complete.
Stage 19 is designed but implementation has not started.

Begin at 19.1 with the run API and optional console reporting. I approved
sim.run(duration), sim.run(duration, {.save_interval = days(2), .console = true}),
plot::system(sim, duration), plotting a reusable run and plotting an explicit
sim.record(...) history. One run must supply system, energy and momentum plots
without rerunning the solver. Keep physical conversions inside Astro.

Use ImPlot for 2D and ImPlot3D for 3D. Keep plotting optional. Retain both
energy vs measured elapsed runtime and energy error vs runtime at a fixed
physical horizon in the integrator comparison plan.

Show me the first checkpoint's public API, proposed code, files and tests
before editing. Ask only about unresolved design choices. Do not commit or push.
```
