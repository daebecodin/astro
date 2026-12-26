from conan import ConanFile
from conan.tools.cmake import CMake, cmake_layout
from conan.tools.files import get


class ImPlot3D(ConanFile):
    name = "implot3d"
    version = "0.5"
    license = "MIT"
    homepage = "https://github.com/brenocq/implot3d"
    package_type = "static-library"
    settings = "os", "arch", "compiler", "build_type"
    exports_sources = "CMakeLists.txt"
    generators = "CMakeDeps", "CMakeToolchain"

    def requirements(self):
        self.requires("imgui/1.92.9b", transitive_headers=True)

    def layout(self):
        cmake_layout(self)

    def source(self):
        get(self, f"https://codeload.github.com/brenocq/implot3d/tar.gz/refs/tags/v{self.version}",
            sha256="61cb7730a4272fa7fde0c2b52c7c238064488d039ff0de43fa2e62aa2ddb9a2f",
            filename="implot3d.tar.gz", strip_root=True, destination="src")

    def build(self):
        cmake = CMake(self)
        cmake.configure()
        cmake.build()

    def package(self):
        CMake(self).install()

    def package_info(self):
        self.cpp_info.libs = ["implot3d"]
