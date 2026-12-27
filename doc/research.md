# Intended research with Astro

These proposed studies explore how self-gravitating systems change shape, settle
into equilibrium, or break apart. The first two use point masses. The third
requires a fluid model to resolve mass loss within a star.

## 1. Tidal stability of a moving binary

**How do translational velocity, encounter distance and orbital orientation influence the tidal stability of a binary system?**

Start with a circular binary passing a much more massive third body. Measure
the incoming velocity of the binary's center of mass **relative to the third
body**. As a control, add the same velocity to all three bodies and verify
that their relative trajectories agree within numerical error.

- Vary the incoming speed at large separation, closest approach, and inclination
  between the binary and encounter orbital planes. Include prograde and
  retrograde encounters. Sample several binary phases at closest approach.
- Hold the component masses, initial separation, and perturber mass fixed.
  Record the actual closest approach for each run because gravity bends the path.
- Once the external tide has weakened, measure the pair's relative orbital
  energy. For surviving binaries, compare the final semimajor axis and
  eccentricity with their initial values. Flag unresolved encounters separately.

**First figure** — Plot the fraction of binaries that remain bound across
sampled phases against closest approach, with separate curves for prograde
and retrograde encounters at one incoming speed.

Reading — [Tidal Disruption of Inclined or Eccentric Binaries by Massive Black Holes](https://arxiv.org/abs/1804.02911).

## 2. Evolution toward virial equilibrium

**How does the initial distribution of mass and velocity influence the evolution of a self-gravitating system toward virial equilibrium?**

Compare isolated clusters with smooth and clumpy spatial distributions.
Begin with equal-mass particles, fixed total mass, and the same initial
half-mass radius. Repeat each configuration with several random seeds.

- Vary the initial velocity dispersion, then compare radial and isotropic
  velocities at the same initial kinetic energy. Later, vary the particle
  mass distribution independently.
- For Newtonian point gravity, define the virial ratio as
  $Q = K_{\mathrm{CM}} / |U|$, where kinetic energy excludes bulk motion
  and $U$ is the gravitational potential energy. A bound system in virial
  equilibrium has $2\langle K_{\mathrm{CM}}\rangle + \langle U\rangle = 0$.
  If gravity is softened, use the force virial for the chosen force law.
- Track the virial ratio, half-mass radius, and escaping mass. Define a settling
  criterion over several crossing times before comparing runs. A single passage
  through $Q = 1/2$ during collapse is insufficient evidence of equilibrium.

**First figure** — Stack virial ratio and half-mass radius against time in
initial crossing times. Compare smooth and clumpy clusters at the same initial
virial ratio and show the spread across seeds.

Reading — [The early dynamical evolution of cool, clumpy star clusters](https://arxiv.org/abs/1004.5244).

## 3. Stellar tidal disruption

**How do encounter depth and the star's internal density profile determine
whether a star survives, loses part of its mass, or is completely disrupted?**

Begin with a self-gravitating fluid star on a nearly parabolic encounter with
a massive black hole. Use Newtonian gravity for encounters sufficiently far
from the black hole that relativistic effects can be neglected.

- Estimate the tidal radius as $r_t \approx R_\star (M_{\mathrm{BH}}/M_\star)^{1/3}$.
  Here $R_\star$ and $M_\star$ are the initial stellar radius and mass,
  and $M_{\mathrm{BH}}$ is the black hole mass.
- Vary the penetration factor $\beta = r_t/r_p$, where $r_p$ is the
  pericenter distance. Compare stellar profiles at fixed mass and radius.
- Measure the mass that remains gravitationally bound to the stellar remnant
  after the encounter. Track debris bound to the black hole separately.
  Check whether the inferred disruption boundary changes with resolution.

**First figure** — Plot the surviving core mass fraction against $\beta$
for each stellar profile, alongside density snapshots near pericenter.

**Prerequisite** — Develop and validate small, templated smoothed particle
hydrodynamics (SPH) functions for density, pressure, and acceleration. Verify
that an isolated model star maintains its density profile before introducing
the black hole. A fixed polytropic pressure law cannot capture shock heating.
Include thermal energy evolution before drawing conclusions about shocked debris.

Reading — [The fine line between total and partial tidal disruption events](https://arxiv.org/abs/1702.07730).

## Reproducibility

Record initial conditions, units, seeds, gravity settings, integrator,
timestep or tolerance, sampling times, stopping criteria, and Astro revision.
Check conservation errors and repeat representative runs at finer numerical
resolution, especially near transitions between outcomes.
