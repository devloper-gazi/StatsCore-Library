from conan import ConanFile
from conan.tools.cmake import CMakeToolchain, CMake, cmake_layout


class StatsCoreConan(ConanFile):
    name = "statscore"
    version = "1.0.0"
    license = "MIT"
    author = "Mahmut Gazi Güzel"
    url = "https://github.com/devloper-gazi/StatsCore-Library"
    description = "Production-grade statistical special functions library"
    topics = ("statistics", "mathematics", "numerical", "scientific-computing")
    settings = "os", "compiler", "build_type", "arch"
    options = {
        "shared": [True, False],
        "fPIC": [True, False],
        "header_only": [True, False]
    }
    default_options = {
        "shared": False,
        "fPIC": True,
        "header_only": False
    }
    exports_sources = "CMakeLists.txt", "src/*", "include/*", "cmake/*"

    def config_options(self):
        if self.settings.os == "Windows":
            del self.options.fPIC

    def layout(self):
        cmake_layout(self)

    def generate(self):
        tc = CMakeToolchain(self)
        tc.variables["STATSCORE_BUILD_SHARED"] = self.options.shared
        tc.variables["STATSCORE_BUILD_STATIC"] = not self.options.shared
        tc.variables["STATSCORE_BUILD_HEADER_ONLY"] = self.options.header_only
        tc.variables["STATSCORE_BUILD_TESTS"] = False
        tc.variables["STATSCORE_BUILD_EXAMPLES"] = False
        tc.generate()

    def build(self):
        if not self.options.header_only:
            cmake = CMake(self)
            cmake.configure()
            cmake.build()

    def package(self):
        cmake = CMake(self)
        cmake.install()

    def package_info(self):
        if self.options.header_only:
            self.cpp_info.bindirs = []
            self.cpp_info.libdirs = []
            self.cpp_info.defines = ["STATSCORE_HEADER_ONLY"]
        else:
            self.cpp_info.libs = ["statscore"]

        if self.settings.os in ["Linux", "FreeBSD"]:
            self.cpp_info.system_libs.append("m")
