"""Package EleFits, which ConanCenter does not have, without the Elements framework."""

import os

from conan import ConanFile
from conan.tools.cmake import CMake, CMakeToolchain, cmake_layout
from conan.tools.files import copy, get, patch


class EleFits(ConanFile):
    name = "elefits"
    version = "5.3.1"
    license = "LGPL-3.0-or-later"
    homepage = "https://github.com/CNES/EleFits"
    package_type = "static-library"
    settings = "os", "arch", "compiler", "build_type"
    # EleFits uses only headers of Boost, so none of its libraries have to be compiled.
    default_options = {"boost/*:header_only": True}
    exports_sources = "CMakeLists.txt", "patches/*.patch"
    generators = "CMakeDeps"

    def requirements(self):
        """Expose both libraries, because the headers of EleFits include theirs."""
        self.requires("cfitsio/4.6.3", transitive_headers=True)
        self.requires("boost/1.86.0", transitive_headers=True)

    def layout(self):
        """Keep generated CMake files separate from the downloaded source."""
        cmake_layout(self)

    def source(self):
        """Verify the archive of the release before applying the changes, which the patch explains."""
        get(self, f"https://codeload.github.com/CNES/EleFits/tar.gz/refs/tags/{self.version}",
            sha256="9ab588628e2fb9327b3380019ec047e67983f77557bb1f9e6508a688307394ba",
            filename="elefits.tar.gz", strip_root=True, destination="src")
        patch(self, base_path="src", patch_file="patches/astro.patch")

    def generate(self):
        """Pass the version on, which EleFits normally gets from Elements."""
        toolchain = CMakeToolchain(self)
        toolchain.cache_variables["ELEFITS_VERSION"] = self.version
        toolchain.generate()

    def build(self):
        """Compile the static library for the selected Conan profile."""
        cmake = CMake(self)
        cmake.configure()
        cmake.build()

    def package(self):
        """Install the library and its headers. The license asks for a notice of the changes, so add the patch."""
        CMake(self).install()
        copy(self, "*.patch", src=os.path.join(self.source_folder, "patches"),
             dst=os.path.join(self.package_folder, "licenses"))

    def package_info(self):
        """Name the library as find_package() and target_link_libraries() expect it."""
        self.cpp_info.set_property("cmake_file_name", "EleFits")
        self.cpp_info.set_property("cmake_target_name", "EleFits::EleFits")
        self.cpp_info.libs = ["elefits"]
