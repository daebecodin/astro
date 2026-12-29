# Where to go from here

| Next step | Page |
|---|---|
| Add planets, moons and your own bodies | [Particles](../api/particles.md), [Presets](../api/presets.md) |
| Decide what to save | [Recording](../api/recording.md) |
| Measure energies and orbits | [Measurements](../api/measurements.md) |
| Save a run and continue it later | [Files](../files/index.md) |
| Simulate many bodies | [Gravity solvers](../api/gravity.md) |
| Compare speed and accuracy | [Benchmarks](../api/benchmarks.md) |

## Check a result before you trust it

1. **Look at the energy error.** Gravity conserves the energy, so its change shows how good the run is.
2. **Repeat with a smaller step or tolerance.** If the answer changes, the first run was too coarse.
3. **Compare two integrators.** Two different methods rarely make the same mistake.

The [first study](../research/integrators.md) does this for a binary star.
