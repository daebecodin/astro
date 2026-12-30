# Installation

## Requirements

You need a **C++23** compiler. The tests, files and plots also need CMake 3.23 or newer and Conan 2.

| Compiler | Status, on macOS |
|---|---|
| Clang 23 | Passes all tests, with plots |
| Clang 20, Apple Clang 17, GCC 16 | Pass all tests. Plots are not tested |

The plot window does not build with GCC on macOS, because SDL needs Clang there. Linux and Windows are not tested yet.

The library is header-only, so there is nothing to build before you include it. A build produces the examples and the
tests. Run every command on this page from the root folder of astro.

| You want | Use |
|---|---|
| Everything, with the libraries installed for you | [Conan](#install-and-test) |
| To run the CMake steps yourself or from an editor | [CMake](#cmake) |
| One program without a build system | [GCC](#one-program) or another compiler directly |

## Install and test

These packages are not on ConanCenter. Create them once on each computer:

```sh
git clone https://github.com/daebecodin/astro-units ../astro-units
conan create ../astro-units --build=missing
conan create io/conan/csv-parser
```

Then build astro and run its tests:

```sh
conan build . --build=missing
ctest --preset conan-release --output-on-failure
```

Add an option to `conan build` for each extra part. Some need one more package first:

| Option | Adds | Create first |
|---|---|---|
| `-o '&:with_hdf5=True'` | `io::hdf5` | Nothing |
| `-o '&:with_fits=True'` | `io::fits`, with [EleFits](https://github.com/CNES/EleFits) | `conan create io/conan/elefits --build=missing` |
| `-o '&:with_plots=True'` | `plot.h` and the plotting [examples](https://github.com/daebecodin/astro/tree/main/examples) | astro-plot, as below |

```sh
git clone https://github.com/daebecodin/astro-plot ../astro-plot
conan create ../astro-plot/conan/implot3d --build=missing
conan create ../astro-plot --build=missing
```

`astro-units` and `csv-parser` hold only headers, so one package serves every compiler. `astro-plot`, its patched ImPlot3D
and EleFits are compiled. Create them again for each compiler you use.

EleFits is under the LGPL 3. Read the [license notes](#fits) before you share a program that contains it.

To try one program without a build system, you only need the two repositories:

```sh
mkdir -p build
clang++ -std=c++23 -O2 -I. -I../astro-units/include examples/simulation.cpp -o build/simulation
./build/simulation
```

The sections below cover GCC, all options and the example programs.

## Use it in your project

Require the units in your own `conanfile.py`, and `astro-plot/0.1.0` as well if you plot:

```python
self.requires("astro-units/0.1.0")
```

Then add astro as a subdirectory:

```cmake
add_subdirectory(astro)
target_link_libraries(my_app PRIVATE astro)
```

| Target | Turn on with | What it gives you |
|---|---|---|
| `astro` | Always there | Simulations, measurements, benchmarks and printing |
| `astro_csv` | `set(ASTRO_CSV ON)` | `io::csv` |
| `astro_hdf5` | `set(ASTRO_HDF5 ON)` | `io::hdf5` |
| `astro_fits` | `set(ASTRO_FITS ON)` | `io::fits` |
| `astro_plots` | `set(ASTRO_PLOT ON)` | `plot.h`, drawn in the browser |

Set the switches before `add_subdirectory`. CSV, HDF5 and FITS also need their packages from astro's [conanfile.py](https://github.com/daebecodin/astro/blob/main/conanfile.py).

## Build options

Core library, CSV files, one example and the tests:

```sh
conan build . --build=missing
ctest --preset conan-release --output-on-failure
./build/Release/astro_simulation
```

Everything, including HDF5 files and plots:

```sh
conan build . --build=missing -o '&:with_hdf5=True' -o '&:with_plots=True'
ctest --preset conan-release --output-on-failure
./build/Release/astro_figure_eight                 # opens in the browser
./build/Release/astro_export                       # writes output/binary.png
```

ConanCenter has csv-parser only up to 5.3, so [the recipe here](https://github.com/daebecodin/astro/blob/main/io/conan/csv-parser/conanfile.py)
packages the newer release. One package serves every compiler, because it holds only a header.

### FITS

```sh
conan create io/conan/elefits --build=missing      # once for each compiler, installs EleFits 5.3.1
conan build . --build=missing -o '&:with_fits=True'
```

This installs [EleFits](https://github.com/CNES/EleFits) with CFITSIO and the headers of Boost, and adds the
CMake target `astro_fits`. Programs that link it get [`io::fits`](../files/fits.md) in `io.h`.

[The recipe](https://github.com/daebecodin/astro/blob/main/io/conan/elefits/conanfile.py) compiles EleFits without its Elements framework, which
normally has to be installed by hand. [One patch](https://github.com/daebecodin/astro/blob/main/io/conan/elefits/patches/astro.patch) lists every
change and the reason for it. Two of them fix memory errors: one when a file with tables is closed, and one
when a text fills its whole column, as in files from Astropy.

It also makes CFITSIO accept paths with brackets, such as `orbit (1).fits`.

If you installed the package before these changes, run `conan create` again.

EleFits is under the LGPL 3, unlike the other libraries. This does not matter as long as you only run your
programs. If you give one that links `astro_fits` to others, include the license and the patch, and let them
replace EleFits with their own version, for example by sharing your source code. Both files are in the
`licenses` folder of the package. This is only a summary, and the license itself has the exact conditions.
Programs that do not link `astro_fits` are not affected.

### Options

Pass the options on every run. Conan does not remember them.

| Option | Default | Enables |
|---|---|---|
| `-o '&:with_tests=False'` | on | Turns the tests off |
| `-o '&:with_hdf5=True'` | off | HDF5 storage |
| `-o '&:with_fits=True'` | off | [EleFits](#fits) for FITS files |
| `-o '&:with_plots=True'` | off | Plots and the plotting examples |
| `-s build_type=Debug` | `Release` | A debug build in `build/Debug` |
| `-pr:a <profile> -of <folder>` | `default` | Another compiler in its own folder |

### Programs

| Program in `build/Release` | Needs | Shows |
|---|---|---|
| `astro_simulation` | nothing | A binary system printed in the terminal |
| `astro_figure_eight` | plots | The three-body figure-eight orbit |
| `astro_binary` | plots | A binary orbit |
| `astro_viewer` | plots | Two views of one orbit on a shared clock |
| `astro_bench` | plots | Accuracy and runtime of the integrators |
| `astro_export` | plots | Nothing on screen. Saves a PNG in `output/` |
| `astro_hdf5_viewer` | plots and HDF5 | A saved run compared with a second integrator |

## CMake

Conan installs the libraries and writes a preset. CMake does the rest:

```sh
conan install . --build=missing -o '&:with_hdf5=True' -o '&:with_plots=True'
cmake --preset conan-release
cmake --build --preset conan-release --parallel
ctest --preset conan-release --output-on-failure
```

After changing code, repeat only the last two commands. To build and run one program:

```sh
cmake --build --preset conan-release --target astro_binary
./build/Release/astro_binary
```

### CMake switches

The Conan options set these for you.

| Switch | Enables | Needs |
|---|---|---|
| `BUILD_TESTING` | Tests | GoogleTest |
| `ASTRO_CSV` | CSV files. Always on with Conan | csv-parser 5 |
| `ASTRO_HDF5` | HDF5 storage | HighFive 3 and HDF5 |
| `ASTRO_FITS` | FITS files | The patched EleFits, CFITSIO and Boost headers |
| `ASTRO_PLOT` | Plots and the plotting examples | astro-plot |

Plots open in the browser. For a window, include `plots/implot.h` and link `plots_gui`, as the
[astro-plot guide](https://daebecodin.github.io/astro-plot/api/show-and-save/) shows.

## GCC

GCC 16 passes the core, HDF5 and benchmark tests on macOS.

On a Mac, plain `gcc` and `g++` are Apple Clang. Install GCC with `brew install gcc` and call it by
its version:

```sh
g++-16 --version
```

### One program

```sh
mkdir -p build
g++-16 -std=c++23 -O2 -I. -I../astro-units/include examples/simulation.cpp -o build/simulation
./build/simulation
```

Replace the example with your own file. `-I.` lets it include `astro.h` and `io.h`, and the second folder holds the units. Apple Clang 17
builds the same program with `clang++` in place of `g++-16`. On Linux, add `-pthread`, because gravity
can use several threads.

### Tests and HDF5

Create a Conan profile once. This one is for Apple silicon:

```sh
cat > ~/.conan2/profiles/gcc16 <<'END'
[settings]
arch=armv8
build_type=Release
compiler=gcc
compiler.cppstd=23
compiler.libcxx=libstdc++11
compiler.version=16
os=Macos

[conf]
tools.build:compiler_executables={"c": "gcc-16", "cpp": "g++-16"}
tools.cmake.cmaketoolchain:user_presets=
END
```

The empty `user_presets` keeps the `conan-release` preset on your default build. Then build into a
separate folder:

```sh
conan build . -pr:a gcc16 -of build/gcc16 --build=missing -o '&:with_hdf5=True'
ctest --test-dir build/gcc16/build/Release --output-on-failure
./build/gcc16/build/Release/astro_simulation
```

Leave `with_plots` off. The plot window needs SDL, which needs an Apple compiler feature that GCC lacks.

## Problems

- **Conan cannot find `astro-units`, `astro-plot`, `implot3d` or `vincentlaucsb-csv-parser/5.11.0`.** Create
  the [packages](#install-and-test) once.
- **Conan cannot find `elefits/5.3.1`.** Run `conan create io/conan/elefits --build=missing` once with the
  same profile.
- **`from_chars` is unavailable.** With Apple's standard library, CSV files need macOS 26 or newer as
  the deployment target.
- **A plotting program never finishes linking.** This happens with the macOS LLVM 20 toolchain. Use
  Clang 23, or add `-fuse-ld=lld -Wl,--lto-O1` to the linker flags.
- **A standard view such as `std::views::enumerate` is missing.** Clang 20 and Apple Clang 17 do not
  have it. Use Clang 23 or GCC 16.
- **CMake reports another compiler or generator than you asked for.** The folder was configured
  before. Use a new one.
- **The `conan-release` preset is missing.** Run a Conan command first. It writes the preset.
