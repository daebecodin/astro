# Energy of a binary

Leapfrog with a fixed step on an orbit with eccentricity 0.5. The top shows the energies, and the bottom how much their
sum changes.

[Energies and their error](../plots/measurements.html){ .plot .tall }

The error rises at every close approach and falls back. It does not grow over time, which is typical for a symplectic method.

```cpp title="docs/examples/measurements.cpp"
--8<-- "docs/examples/measurements.cpp"
```
