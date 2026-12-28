# Expose Astro as a header-only library with opt-in storage and plotting targets.
cmake_minimum_required(VERSION 3.20)
project(astro LANGUAGES CXX)

# Typed quantities, angles and unit systems, without the simulation code.
add_library(astro_units INTERFACE)
target_compile_features(astro_units INTERFACE cxx_std_23)
target_include_directories(astro_units INTERFACE "${CMAKE_CURRENT_SOURCE_DIR}")

find_package(Threads REQUIRED)
add_library(astro INTERFACE)
target_link_libraries(astro INTERFACE astro_units Threads::Threads)

option(ASTRO_PLOT "Build standalone numerical plots" OFF)
if(ASTRO_PLOT)
    add_subdirectory(plot)
    add_library(astro_plots INTERFACE)
    target_link_libraries(astro_plots INTERFACE astro plots)
endif()

option(ASTRO_CSV "Enable CSV files" OFF)
if(ASTRO_CSV)
    find_package(vincentlaucsb-csv-parser CONFIG REQUIRED)
    add_library(astro_csv INTERFACE)
    target_link_libraries(astro_csv INTERFACE astro vincentlaucsb-csv-parser::vincentlaucsb-csv-parser)
    target_compile_definitions(astro_csv INTERFACE ASTRO_HAS_CSV=1)
endif()

option(ASTRO_HDF5 "Enable HDF5 storage support" OFF)
if(ASTRO_HDF5)
    enable_language(C)
    find_package(HighFive 3 CONFIG REQUIRED)
    add_library(astro_hdf5 INTERFACE)
    target_link_libraries(astro_hdf5 INTERFACE astro HighFive::HighFive)
    target_compile_definitions(astro_hdf5 INTERFACE ASTRO_HAS_HDF5=1)
endif()

# EleFits is under the LGPL, unlike the other libraries. Only programs that link astro_fits contain it.
option(ASTRO_FITS "Enable FITS files" OFF)
if(ASTRO_FITS)
    find_package(EleFits CONFIG REQUIRED)
    add_library(astro_fits INTERFACE)
    target_link_libraries(astro_fits INTERFACE astro EleFits::EleFits)
    target_compile_definitions(astro_fits INTERFACE ASTRO_HAS_FITS=1)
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

    # Compile every units header from a folder that holds only what the units library may use.
    # A new dependency on core/, io/ or plot/ then fails to build. Add a file here only on purpose.
    file(GLOB_RECURSE unit_headers RELATIVE "${CMAKE_CURRENT_SOURCE_DIR}" CONFIGURE_DEPENDS "units/*.h")
    set(unit_dependencies
        common/throw_if.h
        math/concepts.h
        math/throw_if.h
        math/numeric/angle_unit.h
        math/numeric/numerical.h
        math/vector/vec.h
        math/vector/vec2.h
        math/vector/vec3.h
        math/vector/vec_arithmetic.h)
    set(units_only "${CMAKE_CURRENT_BINARY_DIR}/units_only")
    foreach(header IN LISTS unit_headers unit_dependencies)
        configure_file("${header}" "${units_only}/${header}" COPYONLY)
    endforeach()
    list(TRANSFORM unit_headers REPLACE "(.+)" "#include \"\\1\"\n" OUTPUT_VARIABLE unit_includes)
    string(JOIN "" unit_includes ${unit_includes})
    file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/check_units.cpp" CONTENT "${unit_includes}")
    add_library(check_units OBJECT "${CMAKE_CURRENT_BINARY_DIR}/check_units.cpp")
    target_include_directories(check_units PRIVATE "${units_only}")

    add_executable(astro_simulation examples/simulation.cpp)
    target_link_libraries(astro_simulation PRIVATE astro)

    # Build one plotting example, with any extra libraries it needs.
    function(add_plot_example target source)
        add_executable(${target} "examples/${source}")
        target_link_libraries(${target} PRIVATE astro_plots plots_gui ${ARGN})
    endfunction()

    if(ASTRO_PLOT AND PLOTS_GUI)
        add_plot_example(astro_figure_eight figure_eight.cpp)
        add_plot_example(astro_binary binary.cpp)
        add_plot_example(astro_viewer trajectory.cpp)
        add_plot_example(astro_bench benchmark.cpp)
        add_plot_example(astro_export export.cpp)
        if(ASTRO_HDF5)
            add_plot_example(astro_hdf5_viewer hdf5.cpp astro_hdf5)
        endif()
    endif()

    option(BUILD_TESTING "Build unit tests" OFF)
    if(BUILD_TESTING)
        enable_testing()
        add_subdirectory(tests)
    endif()
endif()
