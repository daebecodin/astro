# Project TODOs

Work that spans the library. Plotting has its own list under
[plotting TODOs](plotting.md#plotting-todos).

## Format quantities with `std::format`

**Goal** — Print a physical quantity with its unit, without calling `.value()` or typing
the symbol by hand.

```cpp
std::println("{}", kilometers(5));          // 5 km
std::println("{:.3f}", au(1.52366));        // 1.524 AU
std::println("{:>12.2e}", joules(4.2e33));  // number padded to 12 columns, then J
```

**Design**

- Specialize `std::formatter` for `astro::quantity`, `angle` and `angular_rate`. Keep the
  specializations in one new header, `units/quantity/format.h`, so code that never prints
  does not include `<format>`.
- Inherit from `std::formatter<Real>`. Width, precision and notation then follow the
  standard rules and invalid specifications fail at compile time. The specification applies
  to the number. The unit follows after one space.
- Print the stored value in its stored unit. Formatting never converts. Callers choose a unit
  first, as in `distance.convert<units::kilometer>()`.
- Named units already provide `Unit::symbol`. Dimensionless quantities print only the number.
- Add a formatter for `vec3` of quantities that prints the unit once: `(1, 0, 0) AU`.

**Decide first**

- [ ] Derived units such as `product_unit` and `quotient_unit` have an empty symbol. Options are
  the SI value with base units built from the dimension exponents, as in `3 kg m^2 s^-2`, or a
  compile error that asks for a named unit. The first always prints something. The second never
  changes the number that is shown.
- [ ] Default precision. `std::format` prints the shortest text that restores the value, while
  `io::format` defaults to 8 significant digits.
- [ ] Symbols such as `m/s²` are UTF-8. Decide whether an ASCII form is needed for terminals or
  files that cannot display them.

**Steps**

1. [ ] Write the header and tests for named units, in `float`, `double` and `long double`.
2. [ ] Add the derived-unit rule, dimensionless values, angles and angular rates.
3. [ ] Add the `vec3` formatter.
4. [ ] Use the formatters in `io/reports` only where the printed text stays the same.
5. [ ] Document the format in the README and add a line to an example.

**Check** — Compare the output with `std::format` on the raw value plus the symbol. Cover width,
precision, negative, zero, infinite and NaN values. Compile on Conan Clang 20 and Apple Clang 17.
Existing report output must not change.
