# FITS

For astronomy programs such as TOPCAT, DS9 and Astropy.

Link `astro_fits` to enable `io::fits` in `io.h`. It has the [same calls as `io::csv`](csv.md), and the same
rules for [running, replacing and restarting](hdf5.md#save-reuse-and-restart) as HDF5.

```cpp
const io::fits file("orbit.fits");
file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2), .sampling = {.save = every(days(10))}});
const auto history = file.read();
auto restart = make_sim(file.load({.index = 5}), fixed::leapfrog(days(1)));
```

Everything is in one file, as tables with a unit for each column:

| Table | What it holds |
|---|---|
| `PARTICLES` | One row per particle: `ID`, `NAME`, `MASS`, `RADIUS` |
| `RUN` | One row with all settings and counts, such as `SOLVER_RTOL`. `FORMAT_VERSION` is 1 |
| `TRAJECTORY` | One row per saved time: `TIME`, then `X`, `Y`, `Z`, `VX`, `VY`, `VZ`, each a list over the particles |
| `DIAGNOSTICS` | One row per sample of the step data, only if the run saved any |

A file of particles has only `PARTICLES`, which then also has the columns `X` to `VZ`. Python reads a
trajectory like this:

```python
from astropy.table import QTable
orbit = QTable.read("orbit.fits", hdu="TRAJECTORY")
orbit["X"][:, 1]    # x of the second particle at all times, with its unit
```

Settings are in a table and not in the header, because numbers in a header are texts that can lose their
last digit. All numbers come back exactly.

FITS has its own symbols for some units: `solMass`, `d` and `lyr`. The file uses them, and reading also
accepts ratios such as `km s-1`. `Mearth` and `Mjup` have no official symbol, so other programs may not
know them. As in a CSV file, a system without common symbols gives columns without units.

`load()` takes the units of a file of particles from `MASS`, `X` and `VX`, and throws if one of them is
missing. Use `load(units)` for such a file: columns with a unit are converted, and plain numbers already use
`units`. The state starts at time zero with the default gravity settings.

A file of particles can also come from another program. Capital and small letters in the column names mean
the same, and columns can come in any order. A trajectory needs its table `RUN`. Without it, `read()`,
`load()`, `run()` and `io::print()` all throw and name the missing table. For the same reason, `write()`
refuses a trajectory without settings, for example one from a CSV file of another program.

Astropy names a table only if it is told to: set `table.meta["EXTNAME"] = "PARTICLES"` before `table.write`.

Limits of the format and of the library below it:

- Names lose the spaces at their end.
- A file whose name ends with `.gz` is compressed. Its path cannot contain brackets or parentheses, because
  CFITSIO takes them for instructions there. All other paths work.
- The step data stays in memory until the run ends, because only the last table of a file can grow cheaply.
- A run that throws keeps all of its frames in `orbit.partial.fits`. A program that is killed leaves only the
  complete batches there, of up to 4,096 frames each, and no step data. The settings always match them.

EleFits ends the whole program if it cannot close a file, for example on a full disk.
[fits_file.h](https://github.com/daebecodin/astro/blob/main/io/fits/fits_file.h) therefore closes every file through CFITSIO and throws
`std::filesystem::filesystem_error` with the reason instead. Like HDF5, it also
[checks the free space](hdf5.md#the-file-layout) before it writes, so a full disk is noticed early and the message says how
much space is needed.

CSV and FITS share the names, units and checks of their columns in [io/tables](https://github.com/daebecodin/astro/tree/main/io/tables). A format only
supplies a table with `labels()`, `next()`, `number()` and `text()`. The tests that every format must pass are
in [round_trips.h](https://github.com/daebecodin/astro/blob/main/tests/io/round_trips.h).
