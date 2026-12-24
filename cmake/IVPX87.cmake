include("${CMAKE_CURRENT_LIST_DIR}/IVPX87Modes.cmake")

option(IVP_X87_IPO "Link-time optimization of the numerical code (OFF keeps the plain calling conventions for debuggers)" ON)

function(ivp_enable_numerical_ipo target)
    if(IVP_X87_IPO_SUPPORTED AND IVP_X87_IPO)
        set_target_properties(${target} PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
    endif()
endfunction()

function(ivp_configure_x87_arithmetic target)
    if(NOT TARGET libx87::x87)
        add_subdirectory("${IVP_DIR}/third_party/libx87" "${CMAKE_CURRENT_BINARY_DIR}/libx87")
    endif()
    if(NOT TARGET ivp_softfloat)
        add_subdirectory("${IVP_DIR}/third_party/softfloat"
            "${CMAKE_CURRENT_BINARY_DIR}/softfloat")
    endif()
    add_library(${target} STATIC "${IVP_DIR}/ivp_utility/ivu_x87.cxx" "${IVP_DIR}/ivp_utility/ivu_x87_rows.cxx")
    if(NOT MSVC)
        set_source_files_properties("${IVP_DIR}/ivp_utility/ivu_x87_rows.cxx" PROPERTIES COMPILE_OPTIONS "-ffp-contract=off")
    endif()
    target_link_libraries(${target} PUBLIC libx87::x87 PRIVATE ivp_softfloat)
    target_include_directories(${target} PUBLIC
        $<BUILD_INTERFACE:${IVP_DIR}/ivp_utility>
        $<INSTALL_INTERFACE:include/ivp>)
    target_compile_features(${target} PRIVATE cxx_std_14)
    if(NOT DEFINED IVP_X87_ARITHMETIC_VALUE)
        # Standalone use (tests/numerics): resolve the selections here.
        if(NOT DEFINED IVP_X87_ARITHMETIC OR IVP_X87_ARITHMETIC STREQUAL "")
            set(IVP_X87_ARITHMETIC SOFT)
        endif()
        ivp_resolve_x87_modes()
    endif()
    target_compile_definitions(${target} PUBLIC
        IVP_ENABLE_X87_EMULATION=$<BOOL:${IVP_ENABLE_X87_EMULATION}>
        IVP_X87_ARITHMETIC=${IVP_X87_ARITHMETIC_VALUE}
        IVP_X87_CERTIFICATES=${IVP_X87_CERTIFICATES_VALUE}
        IVP_X87_ARITHMETIC_TRANSCENDENTAL=${IVP_X87_ARITHMETIC_TRANSCENDENTAL_VALUE})
    # The native ABI (control-word synchronisation, ST0 returns) follows how the
    # rest of IVP is compiled, not this target's own flags.
    if(MSVC AND CMAKE_SIZEOF_VOID_P EQUAL 4 AND DEFINED IVP_X87_MSVC_IA32)
        if(IVP_ENABLE_X87_EMULATION AND IVP_X87_MSVC_IA32)
            target_compile_definitions(${target} PRIVATE IVP_X87_NATIVE_ABI=1)
        else()
            target_compile_definitions(${target} PRIVATE IVP_X87_NATIVE_ABI=0)
        endif()
    endif()
    set_target_properties(${target} PROPERTIES
        POSITION_INDEPENDENT_CODE ON
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON)

    include(CheckIPOSupported)
    check_ipo_supported(RESULT supported LANGUAGES CXX)
    set(IVP_X87_IPO_SUPPORTED "${supported}" CACHE INTERNAL
        "Compiler support for numerical interprocedural optimization")
    ivp_enable_numerical_ipo(ivp_softfloat)
    ivp_enable_numerical_ipo(${target})
endfunction()
