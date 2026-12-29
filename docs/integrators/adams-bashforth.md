# Adams–Bashforth

```cpp
auto sim = make_sim(stars, fixed::adams_bashforth(hours(6)));
```

A fourth-order method that reuses the last three slopes, so it needs only one new force evaluation for each step.

**Use it** for smooth problems where the forces are expensive.

**Avoid it** for close encounters, and for runs in many short parts. Every shortened step throws the old slopes away.

## How it works

[OdeAdamsBashforth](https://github.com/daebecodin/astro/blob/main/core/ode/fixed/ode_adams_bashforth.tpp) starts with three RK4 steps, saving the first slope of each. With equally spaced samples $f_i=f(t_i,y_i)$, each subsequent step needs just one new evaluation.

$$
y_{n+1}=y_n+\frac{h}{24}(55f_n-59f_{n-1}+37f_{n-2}-9f_{n-3})
$$

History persists across solve calls. A change in step length starts a new sequence with RK4. This includes a shortened `exact` step and the return to the configured timestep. Reset the solver when changing the force law or its parameters so old slopes are discarded.
