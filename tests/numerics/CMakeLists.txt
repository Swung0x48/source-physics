cmake_minimum_required(VERSION 3.25)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(ivp_numerics_tests LANGUAGES C CXX)
    enable_testing()
    get_filename_component(IVP_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
    include("${IVP_DIR}/cmake/IVPX87.cmake")
    ivp_configure_x87_arithmetic(ivp_x87_arithmetic)
endif()

if(IVP_NUMERICS_WASM)
    add_executable(ivp_ext80_wasm ext80_wasm.cxx)
    target_link_libraries(ivp_ext80_wasm PRIVATE ivp_x87_arithmetic)
    target_compile_features(ivp_ext80_wasm PRIVATE cxx_std_11)
    set_target_properties(ivp_ext80_wasm PROPERTIES SUFFIX ".wasm")
    # Extended multiplication uses the compiler runtime on wasm32.
    target_link_options(ivp_ext80_wasm PRIVATE -Wl,--export=ivp_ext80_arithmetic)
    if(EMSCRIPTEN)
        target_link_options(ivp_ext80_wasm PRIVATE --no-entry -sSTANDALONE_WASM=1)
    else()
        target_link_options(ivp_ext80_wasm PRIVATE -nostartfiles -Wl,--no-entry -Wl,--export=__wasm_call_ctors)
    endif()
    ivp_enable_numerical_ipo(ivp_ext80_wasm)
    find_program(IVP_NODE_EXECUTABLE node)
    if(IVP_NODE_EXECUTABLE)
        add_test(NAME ivp_x87_wasm_precision
            COMMAND "${IVP_NODE_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/run_wasm.cjs"
                $<TARGET_FILE:ivp_ext80_wasm>)
    endif()
    return()
endif()

add_executable(ivp_ext80_test ext80_arithmetic_test.cxx)
target_link_libraries(ivp_ext80_test PRIVATE libx87::x87)
target_compile_features(ivp_ext80_test PRIVATE cxx_std_11)
add_test(NAME ivp_ext80_arithmetic COMMAND ivp_ext80_test)

add_executable(ivp_arithmetic_test x87_precision_test.cxx)
target_link_libraries(ivp_arithmetic_test PRIVATE ivp_x87_arithmetic)
set_target_properties(ivp_arithmetic_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
add_test(NAME ivp_x87_precision COMMAND ivp_arithmetic_test)

add_executable(ivp_runtime_state_test x87_runtime_state_test.cxx)
target_link_libraries(ivp_runtime_state_test PRIVATE ivp_x87_arithmetic)
set_target_properties(ivp_runtime_state_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
add_test(NAME ivp_x87_runtime_state COMMAND ivp_runtime_state_test)

add_executable(ivp_fast_path_test x87_fast_path_test.cxx)
target_link_libraries(ivp_fast_path_test PRIVATE ivp_x87_arithmetic)
target_compile_features(ivp_fast_path_test PRIVATE cxx_std_11)
add_test(NAME ivp_x87_fast_path COMMAND ivp_fast_path_test)

add_executable(ivp_packed_arithmetic_test packed_arithmetic_test.cxx packed_layout_reference.cxx)
target_link_libraries(ivp_packed_arithmetic_test PRIVATE ivp_x87_arithmetic)
set_target_properties(ivp_packed_arithmetic_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
add_test(NAME ivp_packed_arithmetic COMMAND ivp_packed_arithmetic_test)

add_executable(ivp_ext80_benchmark ext80_benchmark.cxx)
target_link_libraries(ivp_ext80_benchmark PRIVATE libx87::x87)
target_compile_features(ivp_ext80_benchmark PRIVATE cxx_std_11)

add_executable(ivp_arithmetic_benchmark ext80_benchmark.cxx)
target_compile_definitions(ivp_arithmetic_benchmark PRIVATE IVP_BENCHMARK_ARITHMETIC)
target_link_libraries(ivp_arithmetic_benchmark PRIVATE ivp_x87_arithmetic)
target_compile_features(ivp_arithmetic_benchmark PRIVATE cxx_std_11)

foreach(target ivp_ext80_test ivp_arithmetic_test ivp_fast_path_test ivp_runtime_state_test
    ivp_ext80_benchmark ivp_arithmetic_benchmark)
    ivp_enable_numerical_ipo(${target})
endforeach()

get_target_property(certificates ivp_x87_arithmetic IVP_CERTIFICATES_ENABLED)
if(certificates)
    add_executable(ivp_certified_test x87_certified_test.cxx)
    target_link_libraries(ivp_certified_test PRIVATE ivp_x87_arithmetic)
    target_compile_features(ivp_certified_test PRIVATE cxx_std_11)
    if(MSVC)
        target_compile_options(ivp_certified_test PRIVATE /fp:precise)
    else()
        target_compile_options(ivp_certified_test PRIVATE -ffp-contract=off)
    endif()
    add_test(NAME ivp_x87_certified COMMAND ivp_certified_test)
    set_tests_properties(ivp_x87_certified PROPERTIES SKIP_RETURN_CODE 77)
endif()
