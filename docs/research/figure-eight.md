# The figure eight

**Which errors grow in a long run?**

Three equal masses can chase each other along a single curve that looks like an eight. Chenciner and Montgomery proved in
2000 that this orbit exists. It is a good test, because the motion repeats forever and any drift comes from the integrator.

[Three bodies on one curve](../plots/figure_eight.html){ .plot }

## Two methods with the same work

Leapfrog needs two force evaluations for a step and RK4 needs four. With twice the step, RK4 does the same work. Both run
for about 1600 periods:

[Energy error over 1600 periods](../plots/figure_eight_error.html){ .plot }

- **RK4** loses energy at a constant rate. After about 700 periods, its error is larger than any error of Leapfrog.
- **Leapfrog** has a larger error from the start. It swings between two limits and does not grow.

The crossing blue curves are not in the motion itself. They appear because only every 230th step is saved.

The lesson is not that one method is better. For a short run, RK4 is more accurate here. For a long one, only a symplectic method keeps the energy within limits.

??? example "The program"

    ```cpp title="docs/examples/figure_eight.cpp"
    --8<-- "docs/examples/figure_eight.cpp"
    ```

## Reading

- Chenciner and Montgomery, [A remarkable periodic solution of the three-body problem in the case of equal masses](https://arxiv.org/abs/math/0011268), 2000.
