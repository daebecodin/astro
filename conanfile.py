from conan import ConanFile
from conan.tools.cmake import CMake, CMakeDeps, CMakeToolchain, cmake_layout


class Astro(ConanFile):
    name = "astro"
    settings = "os", "compiler", "build_type", "arch"
    options = {"with_tests": [True, False], "with_hdf5": [True, False],
               "with_fits": [True, False], "with_plots": [True, False]}
    default_options = {
        "with_tests": True,
        "with_hdf5": False,
        "with_fits": False,
        "with_plots": False,
        "highfive/*:with_eigen": False,
        "highfive/*:with_xtensor": False,
        "hdf5/*:enable_cxx": False,
        "hdf5/*:hl": False,
        "hdf5/*:with_zlib": True,
    }

    def requirements(self):
        self.requires("astro-units/0.1.0", transitive_headers=True)
        # ConanCenter stops at 5.3.0. The recipe in io/conan/csv-parser packages this release.
        self.requires("vincentlaucsb-csv-parser/5.11.0")
        if self.options.with_tests:
            self.test_requires("gtest/1.17.0")
        if self.options.with_plots:
            self.requires("imgui/1.92.9b")
            self.requires("implot/1.1")
            self.requires("implot3d/0.5")
            self.requires("sdl/3.4.16")
        if self.options.with_hdf5:
            self.requires("highfive/3.1.1")
            # HighFive's Conan recipe pins 1.14.3. Keep Astro on 1.14.6.
            self.requires("hdf5/1.14.6", override=True)
        if self.options.with_fits:
            # Not on ConanCenter. The recipe in io/conan/elefits packages it with some fixes.
            self.requires("elefits/5.3.1")

    def layout(self):
        cmake_layout(self)

    def generate(self):
        toolchain = CMakeToolchain(self)
        toolchain.cache_variables["BUILD_TESTING"] = bool(self.options.with_tests)
        toolchain.cache_variables["ASTRO_CSV"] = True
        toolchain.cache_variables["ASTRO_HDF5"] = bool(self.options.with_hdf5)
        toolchain.cache_variables["ASTRO_FITS"] = bool(self.options.with_fits)
        toolchain.cache_variables["ASTRO_PLOT"] = bool(self.options.with_plots)
        toolchain.cache_variables["PLOTS_GUI"] = bool(self.options.with_plots)
        toolchain.generate()
        CMakeDeps(self).generate()

    def build(self):
        cmake = CMake(self)
        cmake.configure()
        cmake.build()
