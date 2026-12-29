# RK4

```cpp
auto sim = make_sim(stars, fixed::rk4(days(1)));
```

The classical Runge–Kutta method of fourth order. Half the step makes the error about 16 times smaller.

**Use it** for short and smooth problems, and to check another method.

**Avoid it** for long runs. Its energy error is small but grows steadily, as the
[figure eight](../research/figure-eight.md) shows.

## How it works

[OdeRK4](https://github.com/daebecodin/astro/blob/main/core/ode/fixed/ode_rk_4.tpp) stores four slopes in `ode_rk<real, 4>`. [OdeERK](https://github.com/daebecodin/astro/blob/main/core/ode/util/ode_erk.h) reuses one trial state. Each trial starts from the same particle positions and velocities $y_n=(\mathbf r_n,\mathbf v_n)$. The callback supplies both derivatives $f=(\dot{\mathbf r},\dot{\mathbf v})$.

$$
\begin{aligned}
k_1 &= f(t_n,y_n) \\
k_2 &= f(t_n+h/2,y_n+h k_1/2) \\
k_3 &= f(t_n+h/2,y_n+h k_2/2) \\
k_4 &= f(t_n+h,y_n+h k_3) \\
y_{n+1} &= y_n + \frac{h}{6}(k_1+2k_2+2k_3+k_4)
\end{aligned}
$$

RK4 swaps in the weighted solution after all four evaluations succeed. If a callback throws, the time, step count and solution stay unchanged. Completed evaluations still count.
