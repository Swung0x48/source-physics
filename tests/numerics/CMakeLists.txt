cmake_minimum_required(VERSION 3.12)

if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    project(ivp_numerics_tests LANGUAGES CXX)
    enable_testing()
    get_filename_component(IVP_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
    include("${IVP_DIR}/cmake/IVPX87.cmake")
    ivp_configure_x87_arithmetic(ivp_x87_arithmetic)
endif()

# The vendored Bochs SoftFloat: what the tests compare with.
if(NOT TARGET ivp_softfloat)
    add_subdirectory("${IVP_DIR}/third_party/softfloat" "${CMAKE_CURRENT_BINARY_DIR}/softfloat")
    ivp_enable_numerical_ipo(ivp_softfloat)
endif()

if(IVP_NUMERICS_WASM)
    add_executable(ivp_softfloat_wasm softfloat_wasm.cxx)
    target_link_libraries(ivp_softfloat_wasm PRIVATE ivp_softfloat ivp_x87_arithmetic)
    target_compile_features(ivp_softfloat_wasm PRIVATE cxx_std_11)
    set_target_properties(ivp_softfloat_wasm PROPERTIES
        SUFFIX ".wasm"
        LINK_FLAGS "-nostdlib -Wl,--no-entry -Wl,--export=ivp_softfloat_arithmetic -Wl,--export=__wasm_call_ctors")
    ivp_enable_numerical_ipo(ivp_softfloat_wasm)
    find_program(IVP_NODE_EXECUTABLE node)
    if(IVP_NODE_EXECUTABLE)
        add_test(NAME ivp_x87_wasm_precision
            COMMAND "${IVP_NODE_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/run_wasm.cjs"
                $<TARGET_FILE:ivp_softfloat_wasm>)
    endif()
    return()
endif()

add_executable(ivp_softfloat_test softfloat_arithmetic_test.cxx)
target_link_libraries(ivp_softfloat_test PRIVATE ivp_softfloat)
target_compile_features(ivp_softfloat_test PRIVATE cxx_std_11)
add_test(NAME ivp_softfloat_arithmetic COMMAND ivp_softfloat_test)

add_executable(ivp_arithmetic_test x87_precision_test.cxx)
target_link_libraries(ivp_arithmetic_test PRIVATE ivp_x87_arithmetic)
set_target_properties(ivp_arithmetic_test PROPERTIES
    CXX_STANDARD 98 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
add_test(NAME ivp_x87_precision COMMAND ivp_arithmetic_test)

add_executable(ivp_fast_path_test x87_fast_path_test.cxx)
target_link_libraries(ivp_fast_path_test PRIVATE ivp_x87_arithmetic ivp_softfloat)
target_compile_features(ivp_fast_path_test PRIVATE cxx_std_11)
add_test(NAME ivp_x87_fast_path COMMAND ivp_fast_path_test)

add_executable(ivp_certified_test x87_certified_test.cxx)
target_link_libraries(ivp_certified_test PRIVATE ivp_x87_arithmetic ivp_softfloat)
target_compile_features(ivp_certified_test PRIVATE cxx_std_14)
target_compile_definitions(ivp_certified_test PRIVATE
    $<$<PLATFORM_ID:Windows>:WIN32> $<$<PLATFORM_ID:Linux>:LINUX>)
if(NOT MSVC)
    target_compile_options(ivp_certified_test PRIVATE -ffp-contract=off)
endif()
foreach(part 1 2 3) # other numbers in every part
    add_test(NAME ivp_x87_certified_${part} COMMAND ivp_certified_test 134000 ${part}1)
endforeach()
add_test(NAME ivp_x87_certified_portable COMMAND ivp_certified_test 134000 41)
set_tests_properties(ivp_x87_certified_portable PROPERTIES ENVIRONMENT IVP_X87_PORTABLE=1)
if(MSVC AND CMAKE_SIZEOF_VOID_P EQUAL 8 AND CMAKE_SYSTEM_PROCESSOR MATCHES "AMD64|x86_64")
    # With /arch:AVX, MSVC lets "a == b ? a : b" give the zero of the wrong sign.
    add_executable(ivp_certified_avx_test x87_certified_test.cxx)
    target_link_libraries(ivp_certified_avx_test PRIVATE ivp_x87_arithmetic ivp_softfloat)
    target_compile_features(ivp_certified_avx_test PRIVATE cxx_std_14)
    target_compile_definitions(ivp_certified_avx_test PRIVATE WIN32)
    target_compile_options(ivp_certified_avx_test PRIVATE /arch:AVX)
    foreach(part 1 2 3)
        add_test(NAME ivp_x87_certified_avx_${part} COMMAND ivp_certified_avx_test 134000 ${part}2)
    endforeach()
endif()

add_executable(ivp_softfloat_benchmark softfloat_benchmark.cxx)
target_link_libraries(ivp_softfloat_benchmark PRIVATE ivp_softfloat)
target_compile_features(ivp_softfloat_benchmark PRIVATE cxx_std_11)

add_executable(ivp_arithmetic_benchmark softfloat_benchmark.cxx)
target_compile_definitions(ivp_arithmetic_benchmark PRIVATE IVP_BENCHMARK_ARITHMETIC)
target_link_libraries(ivp_arithmetic_benchmark PRIVATE ivp_x87_arithmetic)
target_compile_features(ivp_arithmetic_benchmark PRIVATE cxx_std_11)

foreach(target ivp_softfloat_test ivp_arithmetic_test ivp_fast_path_test ivp_certified_test
    ivp_softfloat_benchmark ivp_arithmetic_benchmark)
    ivp_enable_numerical_ipo(${target})
endforeach()
