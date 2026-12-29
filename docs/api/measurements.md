# Measurements

```cpp
const auto results = analyze(history);
const auto energy = results.total_energy();
const auto eccentricity = results.eccentricity(first, second);   // of the second body around the first
```

`analyze` works on a recording and on a running simulation. It borrows its argument, so keep that alive. The results have
units, so the system needs a physical scale.

| Of the whole system | Of two bodies |
|---|---|
| `kinetic_energy()`, `potential_energy()`, `total_energy()` | `relative_position(a, b)`, `relative_velocity(a, b)` |
| `linear_momentum()`, `angular_momentum()` | `distance(a, b)`, `relative_speed(a, b)`, `radial_velocity(a, b)` |
| `center_of_mass()`, `center_of_mass_velocity()` | `specific_orbital_energy(a, b)`, `specific_angular_momentum(a, b)` |
| `conservation()` | `semi_major_axis`, `eccentricity`, `inclination`, `orbital_period`, `true_anomaly`, ... |

[Energies of an eccentric binary](../plots/measurements.html){ .plot .tall }

The energy error of Leapfrog rises when the stars come close and falls again afterward. It does not grow from orbit to
orbit. The program is in [Energy of a binary](../examples/measurements.md).

## Formulas of the whole system

| Quantity | Formula |
|---|---|
| Kinetic energy | $K = \frac12 \sum_i m_i \lvert\mathbf v_i\rvert^2$ |
| Total energy | $E = K + U$, with $U$ from [the force law](gravity.md#the-force-law) |
| Momentum | $\mathbf P = \sum_i m_i \mathbf v_i$ |
| Center of mass | $\mathbf R = \sum_i m_i \mathbf r_i / \sum_i m_i$, and $\mathbf V$ in the same way |
| Angular momentum | $\mathbf L = \sum_i m_i\,(\mathbf r_i - \mathbf R) \times (\mathbf v_i - \mathbf V)$, about the center of mass |
| Relative energy error | $(E - E_0) / \lvert E_0\rvert$. Not defined if $E_0$ is zero |

## Formulas of one orbit

$\mathbf r$ and $\mathbf v$ are the position and velocity relative to the primary, and $\mu = G(m_1 + m_2)$.

| Quantity | Formula | Function |
|---|---|---|
| Speed of a circular orbit | $v = \sqrt{\mu/r}$ | `circular_velocity(r, mu)` |
| Speed on any orbit | $v = \sqrt{\mu(2/r - 1/a)}$ | `vis_viva(r, a, mu)` |
| Escape speed | $v = \sqrt{2\mu/r}$ | `escape_velocity(r, mu)` |
| Specific energy | $\varepsilon = v^2/2 - \mu/r$ | `specific_orbital_energy(r, v, mu)` |
| Semi-major axis | $a = -\mu/(2\varepsilon)$ | `semi_major_axis(r, v, mu)` |
| Eccentricity vector | $\mathbf e = \mathbf v \times (\mathbf r \times \mathbf v)/\mu - \mathbf r/r$ | `eccentricity_vector(r, v, mu)` |
| Closest and farthest distance | $a(1-e)$, $a(1+e)$ | `periapsis_distance(a, e)`, `apoapsis_distance(a, e)` |
| Period | $T = 2\pi\sqrt{a^3/\mu}$ | `orbital_period(a, mu)` |
| Axis from the period | $a = \sqrt[3]{\mu(T/2\pi)^2}$ | `semi_major_axis_from_period(T, mu)` |
| Distance on the orbit | $r = p/(1 + e\cos\nu)$ with $p = a(1-e^2)$ | `orbital_radius(p, e, nu)` |
| Kepler's equation | $M = E - e\sin E$ | `kepler_equation(E, e)` |
| Hill radius, for $m \ll M$ | $a\,\sqrt[3]{m/3M}$ | `hill_radius(a, m, M)` |

These functions also work without a simulation:

```cpp
const auto speed = kilometers_per_second(circular_velocity(au(1), constants::solar_gm));
const auto period = days(orbital_period(au(1), constants::solar_gm));
std::println("{:.2f}, {:.2f}", speed, period);                 // 29.78 km/s, 365.26 day
```

**Conventions**

- A circular orbit has no closest point, and an orbit in the xy-plane has no ascending node. These undefined angles are
  zero, and the true anomaly then starts from the next defined direction.
- Only bound orbits have a period. A parabolic orbit has an infinite semi-major axis.
- A purely radial motion or a collision has no orbital elements and throws `std::domain_error`.
- `cartesian_to_keplerian` and `keplerian_to_cartesian` convert between elements and positions, and
  `propagate_kepler(r, v, mu, dt)` moves a two-body orbit by any time, also backward.

## Details

`analysis::physical` uses the same measurement and orbital calculations as `analysis`.
It restores SI quantities and radians for live systems, recorded frames and series.
Series timestamps are physical seconds. Dimensional measurements widen float magnitudes
before SI conversion to accommodate stellar energies and angular momenta.
The physical axis is optional for parabolas and the period is optional for unbound orbits.
Physical analysis requires numerical reference scales. For purely numerical systems,
manual recordings or older files without references, use `analysis` in simulation units.
