# CSV

For spreadsheets, pandas and your own initial conditions.

Link `astro_csv` to enable `io::csv` in `io.h`. A CSV file holds either particles or a trajectory. The
first line names the columns.

| Call | What it does |
|---|---|
| `file.run(sim, {.duration = years(1)})` | Run and save, unless the file already holds this run |
| `file.read()`, `file.read<float>()` | Read a trajectory with its settings |
| `file.load()`, `file.load({.index = 5})` | Load the start or a saved frame, for `make_sim` |
| `file.load(units)` | Load it in other units |
| `file.write(data)` | Write a batch, `initial_conditions` or a trajectory in its own units |
| `io::print(file)`, `io::print(file, {.index = 5})` | Print a summary or one frame |
| `file.exists()` | Check for the file |

The rules for [running, replacing and restarting](hdf5.md#save-reuse-and-restart) are the same as for HDF5.

Particles have one line each:

```
id,name,mass [Msun],radius [km],x [AU],y [AU],z [AU],vx [km/s],vy [km/s],vz [km/s]
0,Sun,1,695700,0,0,0,0,0,0
1,Earth,3.003e-06,6371,1,0,0,0,29.78,0
```

```cpp
const auto start = io::csv("solar_system.csv").load(units::astronomical);
io::print(start);
auto sim = make_sim(start, fixed::leapfrog(days(1)));
```

A trajectory has one line for each particle and saved time:

```
time [yr],id,name,mass [Msun],radius [AU],x [AU],y [AU],z [AU],vx [AU/yr],vy [AU/yr],vz [AU/yr]
0,0,Sun,1,0.00465,0,0,0,0,0,0
0,1,Earth,3.003e-06,4.26e-05,1,0,0,0,6.282,0
```

```cpp
const auto history = sim.run(years(1));
io::csv("orbit.csv").write(history);
const auto copy = io::csv("orbit.csv").read();
```

A run has settings that do not fit into this table, so they go to files next to it:

| File | What it holds |
|---|---|
| `orbit.csv` | The particles at every saved time |
| `orbit.run.csv` | One line per setting, such as `solver.rtol,1e-10`: solver, gravity, exact units, sampling and counts |
| `orbit.diagnostics.csv` | The step data, only if the run saved any |

`write` and `run` create, replace and remove these files together, so move and copy them together too.
Reading checks that they match: the particles, the number of saved times, and the first and last time.
`initial_conditions` are saved as a trajectory with one time, which keeps their starting time and gravity
settings. A trajectory that you put together by hand has no settings, so only its frames are saved.

A file of particles needs no second file. Neither does a trajectory from another program:

- `read()` returns its frames. It has no settings, so names and masses are only checked. Plots,
  distances and `physical(history)` work, but energies throw.
- `load()` returns a state if the file has masses, velocities and units. Its gravity settings are the
  default ones, as for a file of particles. Set the softening or gravity method again if the run used them.
  The time of the frame becomes the starting time. A file of particles always starts at time zero.
- `run()` integrates again and compares every frame. If all are the same, it adds the missing
  `orbit.run.csv`. At the first difference it throws and changes nothing.

The files decide the units, so nobody has to repeat them. With `orbit.run.csv`, its exact units apply.
Without it:

- `read()` uses the units of `time` and `x`, and converts the other columns to them. `history.units()`
  and `physical(history)` know them too. Without a mass column, the mass unit is the
  kilogram. A trajectory names all of its units or none. Without any, its numbers stay plain.
- `load()` uses the units of `mass` and `x` and the time in `vx`. Every column has to name its unit, and
  the velocity needs the same length as the position. If the file leaves a unit open, as with AU and
  km/s above, it throws. G depends on the units, so a guess could change the physics.
- `load(units)` works for every file. It follows the rule of `particle_batch`: a column that names a
  unit is converted, and plain numbers already use the units of the batch. A file with units therefore
  needs a batch with physical units. The starting time and the softening of a run are converted too.

| Column | Units |
|---|---|
| `id`, `name` | none. Without `id`, the particles are numbered from zero |
| `time`, for trajectories | `s`, `min`, `h`, `day`, `yr`, `Myr`, `Gyr` |
| `mass` | `kg`, `Mearth`, `Mjup`, `Msun` |
| `gm`, instead of `mass` in a file of particles | a length cubed over a time squared, such as `km3/s2`, `km^3/s^2` or `km³/s²`. Needs `load(units)`, because it leaves the mass unit open |
| `radius` | `m`, `km`, `AU`, `pc`, `kpc`, `Mpc`, `ly` |
| `x`, `y`, `z` | the same as `radius` |
| `vx`, `vy`, `vz` | a length over a time, such as `km/s` |

Columns can come in any order. `id`, `name` and `radius` may be missing, and in a trajectory without
settings also the mass and the velocity. The velocity needs all three columns or none. A trajectory always
needs `time` and the position. Positions and velocities are taken as written, without moving the center of
mass. A batch orders its particles by ID, and a trajectory keeps the order of its first time.

Every time of a trajectory needs the same particles with the same names, masses and radii, in any order. The times must
increase, so sort the lines by time first.

Spaces around a field are ignored, and lines without any text are skipped. A comma, quote or line
break in a name needs quotes around the whole name, directly after the comma.

Any other problem throws `std::invalid_argument`, and the message names the line and the column:
`solar_system.csv, line 3, column 'x [AU]': 'abc' is not a finite number`. This covers missing,
unknown and repeated columns, a wrong number of fields, numbers that are not finite or do not fit,
negative masses and radii, repeated IDs, and particles that are missing at some time.

`write()` stores the shortest text that gives the same number again, so reading the file returns exactly
the same numbers in the same units. Names keep everything except the spaces around them. If one of the units has no common symbol, as in most
normalized systems, the file names none of them and holds plain numbers. For a file of particles,
nothing can then notice if `load(units)` gets other units.

An existing file is refused unless `overwrite` is set. If a write fails, for example on a full disk, it
throws `std::filesystem::filesystem_error`, removes the partial files and keeps the previous ones. A run
that fails after its first step stays in `orbit.partial.csv` and its companions.

Lines have different lengths, so loading frame 5 reads all lines before it. `run` reads every line to
recognize a finished run, because anybody can edit the file. Use HDF5 for long runs.

`analysis::differences` also compares a trajectory without settings with a run in the same length and
time units. The mass units may differ, because positions and velocities do not depend on them. Writing
such a trajectory as HDF5 drops its units, because an HDF5 file keeps them with the run settings.

The reader splits lines with [csv-parser](https://github.com/vincentlaucsb/csv-parser) and converts
numbers with `std::from_chars`. The conversions of csv-parser itself change the last digits when they
read a number, and keep only five decimals when they write one.
