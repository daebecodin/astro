# Roadmap

Work that spans the library. Plotting has its own list under
[plotting TODOs](https://github.com/daebecodin/astro-plot/blob/main/doc/plotting.md#plotting-todos).

## Format quantities with `std::format`

**Done** — `units/quantity/format.h` prints quantities, angles, angular rates and `vec2` or `vec3`
quantities with their units. The README shows the common cases.

**Decisions**

- Units without a symbol, such as `product_unit` and `quotient_unit`, print the SI value with
  base units, as in `6 kg m^2 s^-2`. An SI value that does not fit in the stored type throws, as
  `si()` does. Named units are never converted.
- The default precision is that of `std::format`, the shortest text that restores the value.
  Reports keep the 8 significant digits of `io::format`.
- Symbols such as `m/s²` stay UTF-8. There is no ASCII form until a terminal or file needs one.
- `io/reports` is unchanged. No report prints a number directly followed by its unit.

## Support Windows and more compilers

**Goal** — Build and test the library on macOS, Linux and Windows with Clang, GCC and MSVC. A
compiler counts as supported only when every change is built and tested on it.

**Now** — Clang 23, Clang 20 and Apple Clang 17 on macOS pass every test. GCC 16 passes the tests
that need no window.

**Order** — Each step adds as little as possible, so a failure has few possible causes. Take core
and its tests first, then HDF5, then the plotting GUI.

1. [x] GCC 16 on macOS, for the core, HDF5 and benchmark tests. The GUI needs Clang there, because
   SDL requires Objective-C ARC.
2. [ ] Automated builds, for example with GitHub Actions, for the macOS compilers above.
3. [ ] GCC and Clang on Linux.
4. [ ] Clang on Windows through `clang-cl`, with Microsoft's standard library.
5. [ ] MSVC. It needs a recent Visual Studio for explicit object parameters and `matrix[row, column]`.

**Known risks**

- [ ] `core/system/gravity/direct_gravity.tpp` allows vectorized sums with `#pragma clang fp`.
  Other compilers ignore it. Measure the speed there and find an equivalent.
- [ ] Unit symbols such as `m/s²` are UTF-8. MSVC needs `/utf-8`, and the terminal must use UTF-8.
- [ ] The HDF5 and FITS readers and writers pass `path.string()`, which can fail on Windows for names outside
  the system code page.
- [ ] Windows headers define `min` and `max` as macros. Define `NOMINMAX` for the Windows targets.
- [ ] `long double` has the size of `double` on Windows and Apple silicon and is wider on x86-64
  Linux. Check the unit conversions and their tests there.
- [ ] The patched ImPlot3D package must be created on every machine that builds the GUI.
- [ ] The csv-parser package must be created on every machine that uses Conan. Delete the recipe once
  ConanCenter has version 5.11.
- [ ] The patched EleFits package must be created for every compiler that builds FITS files.

**Rules**

- Test for a feature, such as `__cpp_lib_ranges_stride`, and not for a compiler name. Keep the
  test in one helper, as `common/range_views.h` does.
- Compilers round differently. Compare results between compilers within a tolerance, and expect
  exact matches only within one compiler and its settings.
