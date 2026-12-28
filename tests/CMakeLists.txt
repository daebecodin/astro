# Exercise core, benchmark and optional storage and plotting adapters independently.
find_package(GTest REQUIRED)
include(GoogleTest)

add_executable(ode_tests
    core/ode/test_ode_base.cpp
    core/ode/test_ode_adaptive.cpp
    core/ode/test_ode_fixed.cpp
    core/ode/test_free_functions.cpp
    core/ode/test_euler.cpp
    core/ode/test_methods.cpp
    core/ode/test_leapfrog.cpp
    core/ode/test_rk_4.cpp
    core/ode/test_rkf_45.cpp
    core/test_cleanup.cpp
    core/test_range_views.cpp
    core/test_float.cpp
    core/test_thread_pool.cpp
    core/ode/test_dopri_54.cpp
    core/ode/test_high_order.cpp
    core/ode/test_gr_15.cpp
    core/ode/test_adams_bashforth.cpp
    core/ode/test_whfast.cpp
    math/test_throw_if.cpp
    math/numeric/test_numerical.cpp
    math/statistics/test_distribution.cpp
    core/physics/gravity/test_gravity.cpp
    units/test_units.cpp
    units/quantity/test_quantity_vector.cpp
    units/quantity/test_format.cpp
    units/quantity/test_quantity_range.cpp
    core/physics/orbit/test_quantity_orbit.cpp
    core/physics/mechanics/test_mechanics.cpp
    core/analysis/system/test_conservation.cpp
    core/analysis/system/test_differences.cpp
    core/analysis/system/test_measurements.cpp
    core/analysis/orbit/test_orbital.cpp
    math/storage/test_vec3_soa.cpp
    core/physics/orbit/test_orbit.cpp
    core/physics/orbit/test_orbital_drift.cpp
    core/particle/test_particle_batch.cpp
    core/particle/test_initialization.cpp
    core/particle/test_physical_initialization.cpp
    core/presets/test_presets.cpp
    core/system/gravity/test_direct_gravity.cpp
    core/system/gravity/test_barnes_hut.cpp
    core/system/test_system.cpp
    core/simulation/test_simulation.cpp
    core/simulation/test_api.cpp
    core/simulation/views/test_views.cpp
    core/simulation/recording/test_recorder.cpp
    core/simulation/trajectory/test_trajectory.cpp
)
target_link_libraries(ode_tests PRIVATE astro GTest::gtest_main)
gtest_discover_tests(ode_tests)

if(ASTRO_CSV)
    add_executable(csv_tests io/csv/test_csv.cpp)
    target_link_libraries(csv_tests PRIVATE astro_csv GTest::gtest_main)
    gtest_discover_tests(csv_tests)
endif()

if(ASTRO_HDF5)
    add_executable(hdf5_tests
        io/hdf5/test_disk_space.cpp
        io/hdf5/test_highfive.cpp
        io/hdf5/test_hdf5_writer.cpp
        io/hdf5/test_hdf5_reader.cpp
    )
    target_link_libraries(hdf5_tests PRIVATE astro_hdf5 GTest::gtest_main)
    gtest_discover_tests(hdf5_tests)
endif()

if(ASTRO_FITS)
    add_executable(fits_tests io/fits/test_elefits.cpp io/fits/test_fits.cpp)
    target_link_libraries(fits_tests PRIVATE astro_fits GTest::gtest_main)
    gtest_discover_tests(fits_tests)
endif()

if(ASTRO_PLOT)
    add_executable(trajectory_plot_tests plot/test_trajectory.cpp)
    target_link_libraries(trajectory_plot_tests PRIVATE astro_plots GTest::gtest_main)
    if(ASTRO_HDF5)
        target_link_libraries(trajectory_plot_tests PRIVATE astro_hdf5)
        target_compile_definitions(trajectory_plot_tests PRIVATE ASTRO_TEST_HDF5)
    endif()
    gtest_discover_tests(trajectory_plot_tests)
endif()

add_executable(bench_tests test_bench.cpp)
target_link_libraries(bench_tests PRIVATE astro GTest::gtest_main)
gtest_discover_tests(bench_tests)
