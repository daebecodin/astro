# Expose Astro as a header-only library with opt-in storage and plotting targets.
cmake_minimum_required(VERSION 3.20)
project(astro LANGUAGES CXX)

add_library(astro INTERFACE)
target_compile_features(astro INTERFACE cxx_std_23)
target_include_directories(astro INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")

option(ASTRO_PLOT "Build standalone numerical plots" OFF)
if(ASTRO_PLOT)
    add_subdirectory(plot)
    add_library(astro_plots INTERFACE)
    target_link_libraries(astro_plots INTERFACE astro plots)
endif()

option(ASTRO_HDF5 "Enable HDF5 storage support" OFF)
if(ASTRO_HDF5)
    enable_language(C)
    find_package(HighFive 3 CONFIG REQUIRED)
    add_library(astro_hdf5 INTERFACE)
    target_link_libraries(astro_hdf5 INTERFACE astro HighFive::HighFive)
endif()

# Give clangd a compile command while the project is header-only.
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    # Exercise the minimum supported standard even with a newer Conan profile.
    set(CMAKE_CXX_STANDARD 23)
    set(CMAKE_CXX_STANDARD_REQUIRED ON)
    set(CMAKE_CXX_EXTENSIONS OFF)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
    file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/check_headers.cpp" CONTENT
        "#include \"astro.h\"\n")
    add_library(check_headers OBJECT "${CMAKE_CURRENT_BINARY_DIR}/check_headers.cpp")
    target_link_libraries(check_headers PRIVATE astro)

    option(BUILD_TESTING "Build unit tests" OFF)
    if(BUILD_TESTING)
        enable_testing()
        add_subdirectory(tests)
    endif()
endif()

if(ASTRO_PLOT AND PLOTS_GUI)
    add_executable(astro_binary examples/binary.cpp)
    add_executable(astro_viewer examples/trajectory.cpp)
    add_executable(astro_bench examples/benchmark.cpp)
    target_link_libraries(astro_binary PRIVATE astro_plots plots_gui)
    target_link_libraries(astro_bench PRIVATE astro_plots plots_gui)
    target_link_libraries(astro_viewer PRIVATE astro_plots plots_gui)
    if(ASTRO_HDF5)
        add_executable(astro_hdf5_viewer examples/hdf5.cpp)
        target_link_libraries(astro_hdf5_viewer PRIVATE astro_plots plots_gui astro_hdf5)
    endif()
endif()
