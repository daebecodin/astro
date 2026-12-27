# Project TODOs

Work that spans the library. Plotting has its own list under
[plotting TODOs](plotting.md#plotting-todos).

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
