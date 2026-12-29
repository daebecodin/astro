# Choosing an integrator

**How much accuracy does each integrator give for its work?**

## Setup

Two equal stars on an orbit with eccentricity 0.5, for 100 periods. The orbit is harder than a circle, because the stars
move three times faster at the closest point than at the farthest.

- **Work** is the number of force evaluations. Unlike seconds, it does not depend on the computer.
- **Error** is the largest relative energy error $\lvert E - E_0\rvert / \lvert E_0\rvert$ after any step.
- Fixed methods run with 50 to 3200 steps for each period. Adaptive methods run with several tolerances.

[Accuracy for the same work](../plots/integrators.html){ .plot }

*Each point is one run. Lower and further left is better.*

## Result

| Target error | Fewest evaluations | Method |
|---|---|---|
| $10^{-2}$ | 20,000 | Vern98, and Leapfrog close behind |
| $10^{-6}$ | 41,000 | Vern98 |
| $10^{-8}$ | 60,000 | Vern98 and GR15 |
| $10^{-13}$ | 82,000 | GR15 |

- **Leapfrog** has the flattest line. Half the step makes the error four times smaller, so high accuracy is expensive.
- **RK4** gains a factor of about 30 for each halving at small steps. That is more than the 16 of a fourth-order method. The
  energy error of an orbit can fall faster than the position error.
- **Vern98** needs the least work for errors between $10^{-2}$ and $10^{-8}$.
- **GR15** starts late but falls almost vertically. With 60 % more work than its loosest setting, it reaches the limit of
  `double`. It is the best choice below $10^{-8}$.

## Limits

This is one orbit with two bodies and a moderate number of periods. The order can change for close encounters, many bodies
or millions of periods. The energy error also says nothing about the position: a body can be on the right orbit at the wrong
place. Change the program to your own system before you decide.

??? example "The program"

    ```cpp title="docs/examples/integrators.cpp"
    --8<-- "docs/examples/integrators.cpp"
    ```
