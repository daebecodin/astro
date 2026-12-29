# Files

```cpp
const io::hdf5 file("binary.h5");                              // or io::csv("binary.csv"), io::fits("binary.fits")
file.run(make_sim(stars, fixed::leapfrog(days(1))), {.duration = years(2)}); // runs once, then reuses the file
const auto saved = file.read();                                // the whole run
auto next = make_sim(file.load(), adaptive::dopri54(days(1))); // the initial state, with another integrator
```

`io::hdf5`, `io::csv` and `io::fits` have the same functions:

| Call | Effect |
|---|---|
| `file.run(sim, {.duration = years(2)})` | Runs a copy of `sim` straight into the file |
| `file.write(history)` | Saves a finished run |
| `file.read()` | Returns the whole run |
| `file.load()` | Returns the state to start another simulation from |
| `file.exists()` | Checks whether the file is there |

`file.run` does nothing if the file already holds the same finished run. If the file holds another run, it throws and leaves the file unchanged, unless you add `.overwrite = true`.

| Format | Good for |
|---|---|
| HDF5 | Large runs. The smallest and fastest |
| FITS | Astronomy programs such as TOPCAT and Astropy |
| CSV | Spreadsheets, pandas and your own initial conditions |

Each format has its own page: [HDF5](hdf5.md), [CSV](csv.md) and [FITS](fits.md).

## Print a file

`io::print(file)` prints a summary, and `io::print(file, {.index = 5})` one saved frame. `io::print(history)` does the same for a recording in memory.
