find_package(GTest REQUIRED)
include(GoogleTest)

add_executable(ode_tests
    core/ode/test_ode_base.cpp
    core/ode/test_ode_adaptive.cpp
    core/ode/test_ode_fixed.cpp
    core/ode/test_free_functions.cpp
    core/ode/test_euler.cpp
    core/ode/test_euler_cromer.cpp
    core/ode/test_leapfrog.cpp
    core/ode/test_rk_4.cpp
    core/ode/test_rkf_45.cpp
    core/ode/test_dopri_54.cpp
    core/ode/test_high_order.cpp
    core/ode/test_gr_15.cpp
    core/ode/test_adams_bashforth.cpp
    core/ode/test_whfast.cpp
    math/statistics/test_distribution.cpp
    core/physics/gravity/test_gravity.cpp
    core/units/test_units.cpp
    core/units/quantity/test_quantity_vector.cpp
    core/physics/orbit/test_quantity_orbit.cpp
    core/physics/mechanics/test_mechanics.cpp
    core/analysis/system/test_conservation.cpp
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

if(ASTRO_HDF5)
    add_executable(hdf5_tests
        core/io/hdf5/test_highfive.cpp
        core/io/hdf5/test_hdf5_writer.cpp
        core/io/hdf5/test_hdf5_reader.cpp
    )
    target_link_libraries(hdf5_tests PRIVATE astro_hdf5 GTest::gtest_main)
    gtest_discover_tests(hdf5_tests)
endif()
