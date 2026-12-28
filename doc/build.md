# Build and run

Run every command from the project root. The library is header-only, so there is nothing to
build before you include it. A build produces the examples and the tests.

| You want | Use |
|---|---|
| Everything, with the libraries installed for you | [Conan](#conan) |
| To run the CMake steps yourself or from an editor | [CMake](#cmake) |
| One program without a build system | [GCC](#gcc) or another compiler directly |

You need a C++23 compiler, CMake 3.23 or newer for the presets, and Conan 2 for tests, CSV, HDF5 and
plots.

## Conan

Core library, CSV files, one example and the tests:

```sh
conan create io/conan/csv-parser                   # once, installs csv-parser 5.11
conan build . --build=missing
ctest --preset conan-release --output-on-failure
./build/Release/astro_simulation
```

Everything, including HDF5 files and plots:

```sh
conan create plot/conan/implot3d --build=missing   # once, installs the patched ImPlot3D
conan build . --build=missing -o '&:with_hdf5=True' -o '&:with_plots=True'
ctest --preset conan-release --output-on-failure
./build/Release/astro_figure_eight                 # opens a window
./build/Release/astro_export                       # writes output/binary.png
```

ConanCenter has csv-parser only up to 5.3, so [the recipe here](../io/conan/csv-parser/conanfile.py)
packages the newer release. One package serves every compiler, because it holds only a header.

### FITS

```sh
conan create io/conan/elefits --build=missing      # once for each compiler, installs EleFits 5.3.1
conan build . --build=missing -o '&:with_fits=True'
```

This installs [EleFits](https://github.com/CNES/EleFits) with CFITSIO and the headers of Boost, and adds the
CMake target `astro_fits`. Programs that link it get [`io::fits`](architecture.md#fits-files) in `io.h`.

[The recipe](../io/conan/elefits/conanfile.py) compiles EleFits without its Elements framework, which
normally has to be installed by hand. [One patch](../io/conan/elefits/patches/astro.patch) lists every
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
| `-o '&:with_plots=True'` | off | Plots, the window and the plotting examples |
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

### Without Conan

The core library and `astro_simulation` need no other library:

```sh
cmake -S . -B build/cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build/cmake --parallel
./build/cmake/astro_simulation
```

Add `-DCMAKE_CXX_COMPILER=g++-16` to the first command to choose a compiler. Use a new folder for
each compiler, because CMake keeps the first one it finds.

### With the libraries from Conan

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
| `ASTRO_PLOT` | Plotting headers, without a window | nothing |
| `PLOTS_GUI` | The window, image export and plotting examples. Set `ASTRO_PLOT` too | SDL3, Dear ImGui, ImPlot and the patched ImPlot3D |

See the [plotting guide](plotting.md) to build `plot/` without the rest of the project.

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
g++-16 -std=c++23 -O2 -I. examples/simulation.cpp -o build/simulation
./build/simulation
```

Replace the example with your own file. `-I.` lets it include `astro.h` and `io.h`. Apple Clang 17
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

Leave `with_plots` off. SDL needs an Apple compiler feature that GCC lacks, so the plot window and
image export need Clang on macOS.

## Problems

- **Conan cannot find `vincentlaucsb-csv-parser/5.11.0`.** Run `conan create io/conan/csv-parser` once.
- **Conan cannot find `elefits/5.3.1`.** Run `conan create io/conan/elefits --build=missing` once with the
  same profile.
- **`from_chars` is unavailable.** With Apple's standard library, CSV files need macOS 26 or newer as
  the deployment target.
- **A plotting program never finishes linking.** This happens with the macOS LLVM 20 toolchain. Use
  Clang 23, or the linker setting in the [plotting guide](plotting.md).
- **A standard view such as `std::views::enumerate` is missing.** Clang 20 and Apple Clang 17 do not
  have it. Use Clang 23 or GCC 16.
- **CMake reports another compiler or generator than you asked for.** The folder was configured
  before. Use a new one.
- **The `conan-release` preset is missing.** Run a Conan command first. It writes the preset.
