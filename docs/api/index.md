# API documentation

`astro.h` holds the simulation, `io.h` files and printing, and `plot.h` the figures. Everything of astro is in the
namespace `astro`, except files (`io`) and figures (`plots`).

| Topic | What it covers |
|---|---|
| [Simulation](simulation.md) | `make_sim`, `run`, `solve`, threads, reports |
| [Particles](particles.md) | `particle_batch`, orbits, binaries, subsystems |
| [Presets](presets.md) | The Solar System, moons and binaries |
| [Units](units.md) | Physical and normalized units |
| [Gravity solvers](gravity.md) | Direct sums, Barnes–Hut, softening |
| [Recording](recording.md) | What a run saves, and when |
| [Measurements](measurements.md) | Energy, momentum, orbital elements, formulas |
| [Visualization](visualization.md) | Orbits, measurements and comparisons as figures |
| [Benchmarks](benchmarks.md) | Speed against accuracy |
| [Integrators](../integrators/index.md) | One page for each method |
| [Files](../files/index.md) | HDF5, CSV and FITS |

## The path of a simulation

```mermaid
flowchart LR
    B["particle_batch<br/>or presets"] --> S["make_sim"]
    I["integrator"] --> S
    S --> R["run"]
    R --> H["trajectory"]
    H --> M["analyze"]
    H --> P["plots"]
    H --> F["io::hdf5 · csv · fits"]
    F -->|load| S
```
