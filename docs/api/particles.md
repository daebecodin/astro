# Particles

A `particle_batch` holds the bodies before a simulation starts. It knows its units and gives every body an ID that never
changes.

```cpp
auto stars = presets::binary({"A", solar_masses(1)}, {"B", solar_masses(1)},
                             {.semi_major_axis = au(2)}, units::astronomical);
auto planets = presets::solar_system({.moons = true});

particle_batch bodies(units::astronomical, presets::bodies::sun);
const auto earth = bodies.add(presets::bodies::earth, presets::orbits::earth);
bodies.add({"Probe", 0}, {.semi_major_axis = au(1.5), .eccentricity = 0.2});                    // orbits the Sun
bodies.add({"Comet", kilograms(1e14)}, au(5.0, 0.0, 0.0), kilometers_per_second(0.0, 10.0, 0.0)); // position, velocity
```

## Add a body

| Call | Meaning |
|---|---|
| `add({"Name", mass}, position, velocity)` | A body at a place |
| `add({"Name", mass}, {.semi_major_axis = ...})` | A body on an orbit around the primary |
| `add(primary, {"Name", mass}, orbit)` | The same around another body, by its ID |
| `add_binary(a, b, orbit)` | Two bodies around their common center |
| `add(batch, orbit)` | A whole subsystem, such as a planet with its moons |

The **primary** is the body that orbits refer to. It is the second argument of the batch, usually a star. A mass of zero
makes a tracer: it feels gravity but pulls on nothing.

## Orbital elements

| Field | Symbol | Default |
|---|---|---|
| `.semi_major_axis` | $a$ | From the period, if that is given |
| `.eccentricity` | $e$ | 0 |
| `.inclination` | $i$ | 0 |
| `.longitude_of_ascending_node` | $\Omega$ | 0 |
| `.argument_of_periapsis` | $\omega$ | 0 |
| `.true_anomaly` | $\nu$ | 0, at the closest point |
| `.orbital_period` | $T$ | Not set |

Angles can be `degrees(30)` or plain numbers in radians. List the fields in this order, because C++ requires it. A
hyperbolic flyby has an eccentricity above 1 and a **negative** semi-major axis.

## How orbits become positions

`bodies.add(properties, orbit)` uses the default primary. The overload
`bodies.add(primary, properties, orbit)` selects a primary for that insertion only.
Both resolve a numerical or tagged semi-major axis through `astro::resolve<real>`.
For example, in SI units, `2000.0` and `kilometers(2)` give the same axis.

For bound orbits, supply `.orbital_period = days(365.25)` or a positive number
in batch time units. Purely numerical batches require a number. Single bodies, binaries,
collections and subsystems share the same conversion. Astro derives
a = ∛(μ(T / 2π)²) once during initialization. For a subsystem, μ includes its
total mass and the outer primary's mass.

With a period present, zero (the default axis) means derive the axis. A nonzero
axis must agree with the period within floating-point rounding tolerance. This
allows reusing bound elements from `cartesian_to_keplerian` with the same μ.
For hyperbolic orbits, supply a negative semi-major axis and omit the period.

In `astro::math::grav`, `gravitational_parameter(m, G)` returns Gm for one source.
The two-body overload `gravitational_parameter(M, m, G)` requires the third argument
and returns G(M + m). A massless tracer therefore uses GM. The particle helper
`detail::relative_state` computes Cartesian position and velocity relative to the primary.
The batch adds the primary's position and velocity before storing the particle.

## Binaries and lists

```cpp
particle_batch bodies(units::astronomical);
auto [a, b] = bodies.add_binary(
    {.name = "A", .mass = solar_masses(1)},
    {.name = "B", .mass = solar_masses(1)},
    {.semi_major_axis = au(1)});
```

The elements describe B relative to A. Each star in this circular example starts
0.5 AU from the origin. For either relative position or velocity q, the two values are
−m₂q/(m₁ + m₂) and m₁q/(m₁ + m₂). Only the new pair is centered. Existing particles
and the default primary stay unchanged.

| Call | Input |
|---|---|
| `add(states)` | Cartesian bodies in the batch frame |
| `add(group)` | Each `orbital_body` contains a body and orbit about the default primary |
| `add(primary, group)` | The same grouped inputs about a specified particle ID |
| `add(primary, properties, orbits)` | Equal-length arrays of body properties and orbital elements |

Collections accept arrays, vectors or spans and return IDs in input order. If an insertion
fails, the batch restores its particles and next ID. Reacquire borrowed views after an
insertion attempt because storage may have moved.

## Orbital subsystems

The outer orbit describes the subsystem's barycenter relative to the selected primary.
This example uses idealized circular orbits.

```cpp
particle_batch earth_system(units::astronomical, {"Earth", earth_masses(1)});
earth_system.add({"Moon", earth_masses(0.0123)}, {.semi_major_axis = kilometers(384400)});

particle_batch solar_system(units::astronomical, {"Sun", solar_masses(1)});
auto ids = solar_system.add(earth_system, {.semi_major_axis = au(1)});
```

Use `add(primary, subsystem, orbit)` to choose another destination primary by ID.
For physical batches, `unit_system::conversion_to` prepares length, mass and velocity
conversions once per insertion. Numerical batches must have identical unit systems. The source needs positive total mass and can
include tracers. It needs no default primary.

Astro subtracts the source center of mass and bulk velocity, then places the group
using μ = G(M_primary + M_subsystem). The source stays reusable. The returned IDs
belong to the destination in source storage order. Every member participates in
the same gravity calculation as the other particles. No hierarchy persists.
