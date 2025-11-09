cmake_minimum_required(VERSION 3.14)

project(StatsCore
    VERSION 1.0.0
    DESCRIPTION "Production-grade statistical special functions library"
    LANGUAGES C CXX
)

# Project options
option(STATSCORE_BUILD_SHARED "Build shared library" ON)
option(STATSCORE_BUILD_STATIC "Build static library" ON)
option(STATSCORE_BUILD_HEADER_ONLY "Enable header-only mode" OFF)
option(STATSCORE_BUILD_TESTS "Build test suite" ON)
option(STATSCORE_BUILD_BENCHMARKS "Build benchmarks" OFF)
option(STATSCORE_BUILD_EXAMPLES "Build examples" ON)

# C/C++ standards
set(CMAKE_C_STANDARD 99)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_CXX_STANDARD 11)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Generate compile_commands.json for IDEs
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

# Include CMake modules
list(APPEND CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

# Compiler detection and flags
if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    set(STATSCORE_WARNING_FLAGS
        -Wall -Wextra -Wpedantic -Wshadow -Wconversion
        -Wno-unused-parameter
    )
    set(STATSCORE_OPTIMIZATION_FLAGS -O3 -march=native)
elseif(MSVC)
    set(STATSCORE_WARNING_FLAGS /W4 /WX-)
    set(STATSCORE_OPTIMIZATION_FLAGS /O2)
endif()

# Source files
set(STATSCORE_SOURCES
    src/incomplete_beta.c
    src/incomplete_beta_inv.c
    src/incomplete_gamma.c
    src/incomplete_gamma_complement.c
    src/incomplete_gamma_inv.c
    src/bessel_j.c
    src/bessel_y.c
    src/normal_cdf.c
    src/normal_cdf_inv.c
    src/common.c
)

# Header files
set(STATSCORE_HEADERS
    include/statscore/statscore.h
    include/statscore/statscore_c.h
    include/statscore/statscore_cxx.hpp
    include/statscore/common.h
    include/statscore/config.h
)

# Shared library
if(STATSCORE_BUILD_SHARED)
    add_library(statscore_shared SHARED ${STATSCORE_SOURCES})
    target_include_directories(statscore_shared
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:include>
    )
    target_compile_options(statscore_shared PRIVATE ${STATSCORE_WARNING_FLAGS})
    set_target_properties(statscore_shared PROPERTIES
        OUTPUT_NAME statscore
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR}
        PUBLIC_HEADER "${STATSCORE_HEADERS}"
    )
    target_link_libraries(statscore_shared PRIVATE m)
endif()

# Static library
if(STATSCORE_BUILD_STATIC)
    add_library(statscore_static STATIC ${STATSCORE_SOURCES})
    target_include_directories(statscore_static
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:include>
    )
    target_compile_options(statscore_static PRIVATE ${STATSCORE_WARNING_FLAGS})
    set_target_properties(statscore_static PROPERTIES
        OUTPUT_NAME statscore
        VERSION ${PROJECT_VERSION}
        PUBLIC_HEADER "${STATSCORE_HEADERS}"
    )
    target_link_libraries(statscore_static PRIVATE m)
endif()

# Header-only interface library
if(STATSCORE_BUILD_HEADER_ONLY)
    add_library(statscore_header_only INTERFACE)
    target_include_directories(statscore_header_only
        INTERFACE
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:include>
    )
    target_compile_definitions(statscore_header_only INTERFACE STATSCORE_HEADER_ONLY)
endif()

# Alias for easier consumption
if(STATSCORE_BUILD_SHARED)
    add_library(StatsCore::StatsCore ALIAS statscore_shared)
elseif(STATSCORE_BUILD_STATIC)
    add_library(StatsCore::StatsCore ALIAS statscore_static)
elseif(STATSCORE_BUILD_HEADER_ONLY)
    add_library(StatsCore::StatsCore ALIAS statscore_header_only)
endif()

# Tests
if(STATSCORE_BUILD_TESTS)
    enable_testing()
    add_subdirectory(tests)
endif()

# Benchmarks
if(STATSCORE_BUILD_BENCHMARKS)
    add_subdirectory(benchmarks)
endif()

# Examples
if(STATSCORE_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

# Installation
include(GNUInstallDirs)

if(STATSCORE_BUILD_SHARED)
    install(TARGETS statscore_shared
        EXPORT StatsCoreTargets
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/statscore
    )
endif()

if(STATSCORE_BUILD_STATIC)
    install(TARGETS statscore_static
        EXPORT StatsCoreTargets
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        PUBLIC_HEADER DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/statscore
    )
endif()

if(STATSCORE_BUILD_HEADER_ONLY)
    install(TARGETS statscore_header_only
        EXPORT StatsCoreTargets
    )
    install(DIRECTORY include/statscore
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    )
endif()

# Export targets
install(EXPORT StatsCoreTargets
    FILE StatsCoreTargets.cmake
    NAMESPACE StatsCore::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/StatsCore
)

# Create and install package config
include(CMakePackageConfigHelpers)

configure_package_config_file(
    "${CMAKE_CURRENT_SOURCE_DIR}/cmake/StatsCoreConfig.cmake.in"
    "${CMAKE_CURRENT_BINARY_DIR}/StatsCoreConfig.cmake"
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/StatsCore
)

write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/StatsCoreConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)

install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/StatsCoreConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/StatsCoreConfigVersion.cmake"
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/StatsCore
)
