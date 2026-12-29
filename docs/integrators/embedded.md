# Embedded Runge–Kutta pairs

```cpp
auto sim = make_sim(stars, adaptive::vern98({.dt = days(1), .rtol = 1e-10, .atol = 1e-12}));
```

These methods calculate two results of different order from the same force evaluations. The difference between them is an
estimate of the error, and it decides about the step.

| Method | Orders | Stages | Pair |
|---|---|---|---|
| `adaptive::rkf45` | 5(4) | 6 | Fehlberg |
| `adaptive::dopri54` | 5(4) | 7 | Dormand–Prince |
| `adaptive::vern65` | 6(5) | 9 | Verner |
| `adaptive::rkf78` | 8(7) | 13 | Fehlberg |
| `adaptive::vern98` | 9(8) | 16 | Verner |

**Use them** for smooth orbits. A higher order pays off when the tolerance is small.

**Avoid them** for very long runs, because their energy error drifts.

## How the step is chosen

The error $E$ is scaled with the tolerances, so 1 is the largest allowed value. The next step is

$$
h_{\rm next} = h \cdot \operatorname{clamp}\left(0.9\,E^{-1/(p+1)},\ 0.2,\ 5\right)
$$

with the lower order $p$ of the pair. If $E$ is above 1, the step is rejected and tried again with a smaller one. The
result always uses the higher order.

- Position and velocity both have to meet the tolerance.
- `sim.solver().get_nreject()` counts the rejected steps. A large number means that the first `dt` or the limits do not
  fit the problem.
