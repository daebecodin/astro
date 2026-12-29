# WHFast

```cpp
auto sim = make_sim(planets, fixed::whfast(days(4)));
```

Planets mostly follow Kepler orbits around their star, and pull on each other only a little. WHFast uses this. It moves
every body along its exact Kepler orbit and adds the pull of the other planets as small kicks. The step can therefore be
much longer than with Leapfrog.

**Use it** for planets around one heavy star over a very long time.

**Avoid it** for close encounters, for stars of similar mass and for clusters.

- The first body must have a mass and should be the star. Add the others from the inside outward.
- Keep the step constant for the whole run.
- Each step evaluates the full forces once.

## How it works

[JacobiTransform](https://github.com/daebecodin/astro/blob/main/core/physics/orbit/jacobi.h) takes an ordered mass span and the gravitational constant in matching units. Apply the same transform to positions and velocities. Slot zero represents the system barycenter and drifts freely. Each other slot describes a body relative to the center of mass of the preceding bodies.

[The Kepler solver](https://github.com/daebecodin/astro/blob/main/core/physics/orbit/kepler.h) advances one relative orbit with `propagate_kepler(position, velocity, mu, dt)`. Supply `transform.gravitational_parameter(i)` for that orbit.

[OdeWHFast](https://github.com/daebecodin/astro/blob/main/core/ode/fixed/ode_whfast.tpp) performs a Kepler half drift, one midpoint interaction kick and a second half drift. It returns synchronized Cartesian coordinates after each step. The callback supplies full accelerations. The kick converts them to Jacobi coordinates and removes the Kepler acceleration already integrated by the drifts.

Place a positive-mass primary first, then order bodies from inner to outer. Use a constant step for long runs and avoid close encounters. The baseline method is second order without symplectic correctors.

## Reading

- Rein and Tamayo, [WHFast: a fast and unbiased implementation of a symplectic Wisdom–Holman integrator](https://arxiv.org/abs/1506.01084), 2015.
