# Units

You enter and read values with units, while the integrator works with plain numbers. The unit system of the batch connects
the two.

| Unit system | Good for |
|---|---|
| `units::astronomical` | Planets and stars: AU, solar masses, years |
| `units::galactic` | Galaxies: kpc, solar masses, Myr |
| `units::si` | Meters, kilograms, seconds |
| `units::normalized(au(1), solar_masses(1))` | G = 1, and results can still be converted back |
| `units::normalized()` | G = 1 with plain numbers only |

```cpp
particle_batch bodies(units::astronomical, presets::bodies::sun);
bodies.add({"Comet", kilograms(1e14)}, au(5.0, 0.0, 0.0), kilometers_per_second(0.0, 10.0, 0.0));

const auto data = physical(history);                      // the recording with units
const auto times = days(data.times());
```

The [astro-units](https://daebecodin.github.io/astro-units/) library shows how to create, convert and print quantities.

## Details

`particle_batch` carries the selected `unit_system`. Select `units::normalized(G)` for numerical
experiments or choose physical descriptors such as `units::au`, `units::solar_mass` and
`units::day`. Custom descriptor symbols must have static storage. A default batch uses SI
gravity and leaves recording labels unspecified for compatibility. Its numerical reference
scales are SI. A purely numerical batch has no physical references. A normalized batch
with physical references supports the same conversions as any other physical batch.

The units library owns scale definitions, dimension checks and numerical conversions.
Particle inputs and presets retain tagged values until insertion. A plain number uses
the destination frame. The preset catalog keeps measured JPL values separate from
nominal unit definitions. Distribution functions in `core/physics/distribution/quantity_distribution.h` accept
compatible quantities, preserve the first bound's unit and delegate sampling to
`math::stats`. Random engines remain caller-owned.

`make_system` resolves `system_options` into an immutable `system_config` before taking
particle ownership. A tagged softening length resolves in the batch frame. A numerical
softening already uses the batch length unit. The Barnes–Hut opening criterion is
dimensionless. Only the resolved configuration stores numerical G. The simulation
factory converts the initial step once. Duration overloads convert at entry, and the
recorder resolves scheduled times when a session starts. Neither the force loop nor the
interpolator performs unit conversions.
