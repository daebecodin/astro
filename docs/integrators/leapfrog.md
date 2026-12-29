# Leapfrog

```cpp
auto sim = make_sim(stars, fixed::leapfrog(days(1)));
```

A second-order method in three parts: half a kick, a full drift and another half kick.

$$
\begin{aligned}
\mathbf v_{n+1/2} &= \mathbf v_n + \tfrac h2\,\mathbf a(\mathbf r_n) \\
\mathbf r_{n+1} &= \mathbf r_n + h\,\mathbf v_{n+1/2} \\
\mathbf v_{n+1} &= \mathbf v_{n+1/2} + \tfrac h2\,\mathbf a(\mathbf r_{n+1})
\end{aligned}
$$

**Use it** for long runs and for clusters. It is symplectic: with a constant step, the energy error swings but does not grow
steadily. The [figure eight](../research/figure-eight.md) shows this.

**Avoid it** for very accurate orbits, and for forces that depend on the velocity.

- Each step evaluates the forces twice.
- Keep the step constant. A step that changes during the run destroys the long-term behavior.
- If a force evaluation throws, the last complete state stays intact.
