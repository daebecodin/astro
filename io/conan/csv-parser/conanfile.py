"""Package a csv-parser release that ConanCenter does not have yet."""

import os

from conan import ConanFile
from conan.tools.files import copy, download
from conan.tools.layout import basic_layout


class CsvParser(ConanFile):
    # The name on ConanCenter, so this recipe can go once the version is there.
    name = "vincentlaucsb-csv-parser"
    version = "5.11.0"
    license = "MIT"
    homepage = "https://github.com/vincentlaucsb/csv-parser"
    package_type = "header-library"
    settings = "os", "arch", "compiler", "build_type"

    def layout(self):
        """Keep the downloaded header in a folder of its own."""
        basic_layout(self, src_folder="src")

    def package_id(self):
        """Share one package between all compilers, because nothing is compiled."""
        self.info.clear()

    def source(self):
        """Download the single header of the release and verify its checksum."""
        download(self, f"{self.homepage}/releases/download/v{self.version}/csv.hpp", filename="csv.hpp",
                 sha256="d3406de6d920770a996c9d60b87cec9a44f443a775d9df4992e4d61a2b5fec93")

    def package(self):
        """Install the header, which starts with its license."""
        copy(self, "csv.hpp", src=self.source_folder, dst=os.path.join(self.package_folder, "include"))

    def package_info(self):
        """The header can start threads, which need a library on Linux."""
        self.cpp_info.bindirs = []
        self.cpp_info.libdirs = []
        if self.settings.os in ("Linux", "FreeBSD"):
            self.cpp_info.system_libs.append("pthread")
