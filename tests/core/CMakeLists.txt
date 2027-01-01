# The tests include inline point operations. Apply the same contraction
# rule here as in the IVP libraries, without changing other host targets.
if(IVP_X87_CERTIFICATES AND NOT MSVC AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_compile_options(-ffp-contract=off)
endif()

add_executable(ivp_deferred_deletion_test deferred_deletion_reentrancy.cxx)
target_link_libraries(ivp_deferred_deletion_test PRIVATE
    ivp_physics
    ivp_controller
    ivp_compact_builder
)
set_target_properties(ivp_deferred_deletion_test PROPERTIES
    CXX_STANDARD 98
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)
add_test(NAME ivp_deferred_deletion COMMAND ivp_deferred_deletion_test)

add_executable(ivp_region_test region.cxx)
target_link_libraries(ivp_region_test PRIVATE ivp_utility)
set_target_properties(ivp_region_test PROPERTIES
    CXX_STANDARD 98
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)
add_test(NAME ivp_region COMMAND ivp_region_test)

add_executable(ivp_matrix_copy_test matrix_copy.cxx)
target_link_libraries(ivp_matrix_copy_test PRIVATE ivp_physics ivp_controller ivp_compact_builder)
set_target_properties(ivp_matrix_copy_test PROPERTIES
    CXX_STANDARD 98
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)
add_test(NAME ivp_matrix_copy COMMAND ivp_matrix_copy_test)
if(IVP_X87_CERTIFICATES AND IVP_X87_ARITHMETIC_VALUE EQUAL 1 AND CMAKE_SIZEOF_VOID_P EQUAL 8)
    add_test(NAME ivp_matrix_portable COMMAND ivp_matrix_copy_test)
    set_tests_properties(ivp_matrix_portable PROPERTIES ENVIRONMENT "IVP_X87_PORTABLE=1")
endif()

add_executable(ivp_matrix_precision_test matrix_precision.cxx)
target_link_libraries(ivp_matrix_precision_test PRIVATE ivp_physics)
set_target_properties(ivp_matrix_precision_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
)
add_test(NAME ivp_matrix_precision COMMAND ivp_matrix_precision_test)
set_tests_properties(ivp_matrix_precision PROPERTIES TIMEOUT 10)

add_executable(ivp_time_precision_test time_precision.cxx)
target_link_libraries(ivp_time_precision_test PRIVATE ivp_physics ivp_controller ivp_compact_builder)
set_target_properties(ivp_time_precision_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
)
add_test(NAME ivp_time_precision COMMAND ivp_time_precision_test)

add_executable(ivp_legacy_defects_test legacy_defects.cxx)
target_link_libraries(ivp_legacy_defects_test PRIVATE
    ivp_physics
    ivp_controller
    ivp_compact_builder
)
set_target_properties(ivp_legacy_defects_test PROPERTIES
    CXX_STANDARD 98
    CXX_STANDARD_REQUIRED ON
    CXX_EXTENSIONS OFF
)

foreach(defect
    time_event
    contact_projection
    contact_speed
    edge_ascent
    surface_speed
    triangle_normal
    movement_check_seed
    hull_check_budget
    car_builder
    merge_duplicate
    attach_self
    matrix_cache
    sphere_grid
    contact_reaction
    merged_core
    zero_inertia
    client_data_order
    impact_push_limit
    unordered_compares
)
    add_test(
        NAME ivp_legacy_${defect}
        COMMAND ivp_legacy_defects_test ${defect}
    )
endforeach()

set_tests_properties(ivp_legacy_merged_core PROPERTIES TIMEOUT 5)
if(IVP_ENABLE_X87_EMULATION)
    add_test(NAME ivp_legacy_surface_deviation COMMAND ivp_legacy_defects_test surface_deviation)
    add_test(NAME ivp_legacy_friction_pressure COMMAND ivp_legacy_defects_test friction_pressure)
    add_test(NAME ivp_legacy_constraint_solve COMMAND ivp_legacy_defects_test constraint_solve)
    add_test(NAME ivp_legacy_constraint_rows COMMAND ivp_legacy_defects_test constraint_rows)
    add_test(NAME ivp_legacy_anisotropic_friction COMMAND ivp_legacy_defects_test anisotropic_friction)
    add_test(NAME ivp_legacy_collision_candidates COMMAND ivp_legacy_defects_test collision_candidates)
    add_test(NAME ivp_legacy_collision_steps COMMAND ivp_legacy_defects_test collision_steps)
    add_test(NAME ivp_legacy_collision_speed COMMAND ivp_legacy_defects_test collision_speed)
    add_test(NAME ivp_legacy_slow_damping COMMAND ivp_legacy_defects_test slow_damping)
    add_test(NAME ivp_legacy_gyroscopic_step COMMAND ivp_legacy_defects_test gyroscopic_step)
    add_test(NAME ivp_legacy_virtual_mass COMMAND ivp_legacy_defects_test virtual_mass)
endif()

add_executable(ivp_pointsoup_test pointsoup_backend.cxx)
target_link_libraries(ivp_pointsoup_test PRIVATE ivp_compact_builder)
set_target_properties(ivp_pointsoup_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
)
if(IVP_INCLUDE_QHULL)
    target_compile_definitions(ivp_pointsoup_test PRIVATE IVP_TEST_QHULL_ENABLED)
    if(NOT IVP_REENTRANT_QHULL AND IVP_ENABLE_X87_EMULATION)
        target_compile_definitions(ivp_pointsoup_test PRIVATE IVP_TEST_LEGACY_HULL_ORDER)
    endif()
endif()
add_test(NAME ivp_pointsoup_backend COMMAND ivp_pointsoup_test)
set_tests_properties(ivp_pointsoup_backend PROPERTIES TIMEOUT 30)

if(IVP_INCLUDE_QHULL AND IVP_REENTRANT_QHULL)
    find_package(Threads REQUIRED)
    add_executable(ivp_pointsoup_parallel_test pointsoup_backend.cxx)
    target_compile_definitions(ivp_pointsoup_parallel_test PRIVATE
        IVP_TEST_QHULL_ENABLED IVP_TEST_QHULL_PARALLEL
    )
    target_link_libraries(ivp_pointsoup_parallel_test PRIVATE
        ivp_compact_builder Threads::Threads
    )
    set_target_properties(ivp_pointsoup_parallel_test PROPERTIES
        CXX_STANDARD 11 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF
    )
    add_test(NAME ivp_pointsoup_parallel COMMAND ivp_pointsoup_parallel_test)
    set_tests_properties(ivp_pointsoup_parallel PROPERTIES TIMEOUT 30)
endif()
