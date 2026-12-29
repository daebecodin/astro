# Euler and Euler–Cromer

Two first-order methods with one force evaluation for each step. They differ in a single detail:

=== "Euler"

    ```cpp
    auto sim = make_sim(stars, fixed::euler(hours(1)));
    ```

    Position and velocity both use the old values:

    $$
    \mathbf r_{n+1} = \mathbf r_n + h\,\mathbf v_n, \qquad \mathbf v_{n+1} = \mathbf v_n + h\,\mathbf a_n
    $$

=== "Euler–Cromer"

    ```cpp
    auto sim = make_sim(stars, fixed::euler_cromer(hours(1)));
    ```

    The position uses the **new** velocity:

    $$
    \mathbf v_{n+1} = \mathbf v_n + h\,\mathbf a_n, \qquad \mathbf r_{n+1} = \mathbf r_n + h\,\mathbf v_{n+1}
    $$

With Euler, a planet spirals outward. Euler–Cromer is symplectic, so its orbit stays bounded although the method is no more
accurate for a single step. Use both for teaching and for tests, and [Leapfrog](leapfrog.md) for everything else.
