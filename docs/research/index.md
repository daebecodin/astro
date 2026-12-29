# Research

These pages show how astro answers a question about gravity, from the setup to the figure. Each one is a single program
that you can run and change.

| Study | Question |
|---|---|
| [Choosing an integrator](integrators.md) | How much accuracy does each method give for its work? |
| [The figure eight](figure-eight.md) | Which errors grow in a long run? |

## How a study is built

1. **Ask one question** that a figure can answer.
2. **Fix everything else.** Choose units in which the result does not depend on the size of the system.
3. **Vary one quantity**, and repeat every setting with several phases or random seeds.
4. **Check the numbers.** Repeat with a smaller step or tolerance, and look at the energy error.
5. **Say what is missing**, so that nobody reads more into the figure than it shows.

## What to write down

Record initial conditions, units, seeds, gravity settings, integrator,
timestep or tolerance, sampling times, stopping criteria, and Astro revision.
Check conservation errors and repeat representative runs at finer numerical
resolution, especially near transitions between outcomes.
