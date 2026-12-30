# HDF5

The best format for large runs. Link `astro_hdf5` and include `io.h`.

## Save, reuse and restart

Link `astro_hdf5` to enable `io::hdf5` in `io.h`. Paths accept
`std::filesystem::path` and compatible strings. The library manages file handles.

`io::hdf5` stands for one file. Creating the object does not touch the disk.

| Call | What it does |
|---|---|
| `file.run(sim, {.duration = years(2)})` | Integrate straight into the file, or do nothing if it already holds this run |
| `file.write(data)` | Save particles, initial conditions or a trajectory |
| `file.read()` | Read the whole trajectory |
| `file.load()`, `file.load({.index = 5})` | Load the start or one saved frame for a restart |
| `file.load(units::si)`, `file.load(units::si, {.index = 5})` | The same in other units |
| `file.exists()` | Check for the file |
| `io::print(file)`, `io::print(file, {.index = 5})` | Print the summary or one saved frame |

```cpp
using namespace astro;
const io::hdf5 file("binary.h5");
file.run(make_sim(presets::binary(), fixed::leapfrog(.01)), {.duration = 20});
const auto reference = file.read();
io::print(file.load());
auto dp = make_sim(file.load(), adaptive::dopri54({.dt = .01, .rtol = 1e-10, .atol = 1e-12}));
const auto history = dp.run(20, {.save = every(.01)});
auto restart = make_sim(file.load({.index = 5}), fixed::leapfrog(.01));
```

`file.run` takes these named settings. Only `.duration` is required.

| Setting | Default | Meaning |
|---|---|---|
| `.duration` | | How long to integrate from the current time of `sim` |
| `.sampling` | Every accepted step, exact end | The [run options](../api/recording.md#recording-trajectories), such as `{.save = every(days(10))}` |
| `.compression` | 0 | The gzip level, up to 9 |
| `.overwrite` | `false` | Run again and replace the file, whatever it holds |
| `.flush_on_record` | `true` | See [HDF5 output](#the-file-layout) |

It uses a copy of the simulation, so `sim` does not move, and it returns nothing. The frames go straight to
disk, so a run can be larger than the memory. Call `file.read()` for the trajectory. What it does depends on the file:

| The file | Without `.overwrite` |
|---|---|
| Is missing | Runs and writes the file |
| Holds the same finished run | Does nothing |
| Holds another run, an unfinished one or only particles | Throws `std::invalid_argument`, names the difference and leaves the file alone |

Two runs are the same if the number type, solver settings, particles, units, gravity, sampling, start
and end agree exactly. The end may differ by the solver's roundoff tolerance. Spaces around a name do not
count, because CSV and FITS files lose them.

The file always holds the complete start, for this check and for restarts. `file.run` therefore throws
before it integrates if the sampling leaves out velocities, the initial frame or some of the particles.
Use `file.write(sim.run(...))` for such files, or `sim.record` with a writer if they do not fit in memory.

`file.write` and `file.run` first write to `binary.partial.h5` and rename it when it is complete. An
existing `binary.h5` can therefore never be damaged, and it is always complete. If `file.write` fails,
it removes the partial file. If `file.run` fails after its first step, the frames so far stay there.
Later calls then throw until `.overwrite` is set or the partial file is removed. A program that was
stopped from outside also leaves this file behind.

[io/run.h](https://github.com/daebecodin/astro/blob/main/io/run.h) and `unfinished_file` in [io/files.h](https://github.com/daebecodin/astro/blob/main/io/files.h) hold these rules. They do not
depend on HDF5.

A missing file, a missing folder or an existing file throws
`std::filesystem::filesystem_error` with the reason, as for CSV files. If another program uses the file at
that moment, the call tries again for less than a second before it throws. An HDF5 file from
another program is refused with "is not an Astro recording".

Writing a batch uses epoch zero and default gravity. Write `initial_conditions` to
supply an epoch and gravity options. Both forms store a single frame with the method
label `initial_conditions` and zero steps. Files are protected against overwrite by default.
`file.read()` returns the full trajectory. `file.load()` reads one complete state including
IDs, masses, velocities and gravity. The particles are stored by increasing ID, as in the
original system, even if the recording selected them in another order. A restart creates a
fresh solver at the selected epoch. It does not restore internal step or controller history.

`file.load()` without an index verifies the first timestamp against the recorded start. Use
`io::print(file, {.index = 0})` to inspect the first available sample even when the start was omitted.
`file.load(units)` also converts the epoch and the softening, which the file stores as plain numbers. A file
without physical units cannot be converted and throws `std::invalid_argument`.
Indexed loads use zero-based frame numbers. Subsets and position-only files cannot restart a
simulation.

## The file layout

[HDF5Writer](https://github.com/daebecodin/astro/blob/main/io/hdf5/hdf5_writer.h) creates one file per recording. It accepts the same ordered selection and optional velocities as `trajectory`. Both use [Chunk::capacity](https://github.com/daebecodin/astro/blob/main/core/simulation/trajectory/chunk.h) to target 8 MiB per buffer, capped at 4,096 frames. A larger single frame occupies its own buffer. The writer copies borrowed coordinates before returning from `append()` and reuses the buffer after writing each batch. When exporting an existing trajectory, `write(history)` writes its chunks directly without allocating a second frame buffer. Storage backends use the internal `nbody::detail::trajectory_access` helper to borrow or transfer chunks. Application code uses the frame, path and sample APIs.

The reader and writer share [schema paths and dataset handles](https://github.com/daebecodin/astro/blob/main/io/hdf5/hdf5_schema.h). The root attribute `schema_version` is 1. Dataset dimensions below use F for saved frames and N for selected particles. Times and coordinates retain the simulation scalar type.

| Path | Contents |
|---|---|
| `/particles/id` | N unsigned 64-bit IDs in column order |
| `/trajectory/time` | F strictly increasing simulation times |
| `/trajectory/position/{x,y,z}` | Three F × N coordinate arrays |
| `/trajectory/velocity/{x,y,z}` | Three F × N arrays when velocities are enabled |
| `/diagnostics` | Optional group with accepted-step interval attribute `save_every` |
| `/diagnostics/time` | D accepted-step endpoints, independent of frame count F |
| `/diagnostics/timestep` | D accepted step sizes when selected |
| `/diagnostics/{evaluations,rejections}` | D cumulative unsigned 64-bit counts per selected column |
| `/particles/{name,mass,radius}` | Selected particle properties in column order |
| `/solver`, `/gravity`, `/units` | Attributes for the method, initial timestep, adaptive settings, gravity, labels and optional physical references |
| `/recording` | Sampling attributes and optional `save_times` dataset |
| `/statistics` | Start and end times, samples, accepted steps, rejections and evaluations |

The `/gravity` attributes `solver` and `opening_angle` record the force method and its
configured angle. Legacy schema 1 recordings without either attribute use direct gravity.
A file containing only one of the two attributes is incomplete.

Diagnostic samples use an independent buffer of 4,096 rows. A run shorter than its
diagnostic interval still creates the selected columns with zero rows. Export writes
existing diagnostic vectors directly. A manual trajectory retains its first successful
diagnostic append's interval and column selection for export. Subsequent appends
must use the same settings. Clearing a streaming buffer retains its allocated capacity.

With run statistics, the expected row count is `accepted / save_every` using integer
division. An interrupted recording can contain fewer rows if sampling failed after
an accepted step. Extra rows are always invalid. Manual files without statistics
skip this comparison. Counters may stay constant but cannot decrease across batches.

Physical recordings add four scalar attributes to `/units`. The `meters`, `gm` and
`seconds` attributes give the SI reference values. The `mode` flag is zero for physical
units and one for normalized physical units. The reader accepts older files without
these attributes and rejects partial reference sets.

Manual trajectories without run metadata store only IDs and trajectory datasets. With the default `flush_on_record = true`, completing a recording call writes any partial chunk, stores settings once, updates cumulative statistics and flushes the file. Continuing with the same recorder and open writer extends the datasets. Reopening an existing file for append is unsupported. Enabling overwrite truncates the file at construction.

With `flush_on_record = false`, full chunks still extend the datasets. The writer retains the partial chunk and the latest cumulative run summary until `flush()` or `close()`, even for calls that save no frames. A flush with no pending changes does nothing. A crash can leave dataset lengths ahead of the saved statistics. A flush does not make the file an atomic snapshot or save solver restart state.

Use `flush()` for intermediate manual output and `close()` to report pending write errors. Destruction attempts a final flush but cannot propagate exceptions. After an I/O failure, treat the file as incomplete.

HDF5 1.14 crashes the program if a write fails on a full disk. The writer therefore [checks the free space](https://github.com/daebecodin/astro/blob/main/io/disk_space.h) before it opens a file and before every write. If the data and a reserve of 16 MiB do not fit, it throws `std::filesystem::filesystem_error` with the code `std::errc::no_space_on_device`. Opening a new file needs twice that reserve. What happens to the file depends on the call:

- `file.write(data)` checks the complete size first, so nothing is written. A compressed trajectory is checked one batch at a time, and the partial file is removed.
- `file.run()` checks the reserve before it integrates and then one batch at a time. The frames written so far stay readable in the partial file, but the run settings can be missing.

In both cases an existing file stays as it was. With `overwrite`, the disk needs room for the old and the new file at the same time.

Another program can still fill the disk between a check and the write that follows it.

## The reader

[HDF5Reader](https://github.com/daebecodin/astro/blob/main/io/hdf5/hdf5_reader.h) opens a completed file read-only. Construction checks schema version 1, unique particle IDs, dataset dimensions, axis types and metadata consistency. When present, metadata must satisfy the simulation’s gravity, particle, sampling and solver constraints. Run bounds must be finite and ordered. Coordinates and timestamps are loaded on demand. Use a reader matching the file precision or read float data into doubles. Reading doubles into floats is rejected to avoid silently merging distinct timestamps.

`read()` transfers validated chunks into a trajectory without a second coordinate copy. `read(offset, count)` uses the same chunk budget for selected rows. The range overload always omits run metadata and diagnostics, even if the range covers every frame. The original counters remain available through `reader.metadata()`. Empty ranges at the end of the file are valid.

`frame(index)` returns an owning snapshot. `path(id, offset, count)` selects the time range and one position column per axis. The reader resolves stable IDs through the same sorted slot index as the in-memory trajectory. Time ordering is checked over the rows loaded by trajectory and path reads. Use a full read to check the entire time sequence.

A full read transfers diagnostic vectors into the trajectory. `diagnostics(offset, count)`
loads only the requested diagnostic rows and preserves cumulative counts. Validation
checks increasing times, positive finite timesteps and nondecreasing counters within
the selected rows. Use `diagnostics()` to validate the complete sequence without
loading particle coordinates. A missing diagnostic group disables sampling, while
an empty group with the required zero-length datasets preserves its settings.

## Several simulations at once

[HighFive documents thread-safety limitations](https://highfive-devs.github.io/highfive/) even when HDF5 itself is built with thread safety. Separate file names prevent overwrites but do not guarantee safe simultaneous calls within a process.

For independent runs today, use one process per simulation with a unique output file. Open files inside the owning process. For several simulation threads in one process, keep all HighFive and HDF5 operations on one I/O thread, including creation, reads, writes, metadata updates, flushing and destruction. Never pass open handles between threads.

If asynchronous output becomes necessary, use this design:

1. Each simulation owns its recorder. Copy borrowed state into owned frame buffers before `append()` returns. Never enqueue spans into live solver or recorder memory.
2. Move completed chunks into a bounded queue tagged by run and sequence number. Block producers when full to bound memory and preserve every sample.
3. The I/O thread owns one file per run and writes chunks in order. Send final metadata after the last chunk, then flush and close. Report failures to the producer and wake blocked threads.
4. Test simultaneous runs with distinct IDs and timestamps. Compare files against serial runs and cover queue saturation, write failures and shutdown.

This is a design constraint for future I/O. Today only gravity uses several threads. Everything else, including all I/O, runs on the thread that calls it.
