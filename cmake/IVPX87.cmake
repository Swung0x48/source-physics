include("${CMAKE_CURRENT_LIST_DIR}/IVPX87Modes.cmake")

set(IVP_X87_CERTIFICATES OFF CACHE STRING "Private software x87 expressions: OFF, ON, or CHECK against the model")
set_property(CACHE IVP_X87_CERTIFICATES PROPERTY STRINGS OFF ON CHECK)
function(ivp_configure_certificates target)
    if(NOT IVP_X87_CERTIFICATES MATCHES "^(OFF|ON|CHECK)$")
        message(FATAL_ERROR "IVP_X87_CERTIFICATES must be OFF, ON or CHECK")
    endif()
    if(IVP_X87_ARITHMETIC_VALUE EQUAL 1 AND CMAKE_SIZEOF_VOID_P EQUAL 8 AND IVP_X87_CERTIFICATES)
        set_property(TARGET ${target} PROPERTY IVP_CERTIFICATES_ENABLED TRUE)
        if(IVP_X87_CERTIFICATES STREQUAL "CHECK")
            target_compile_definitions(${target} PUBLIC IVP_X87_CERTIFICATES=2)
        else()
            target_compile_definitions(${target} PUBLIC IVP_X87_CERTIFICATES=1)
        endif()
    endif()
endfunction()

function(ivp_enable_numerical_ipo target)
    if(IVP_X87_IPO_SUPPORTED AND (NOT DEFINED IVP_X87_LIBRARY OR IVP_X87_LIBRARY))
        set_target_properties(${target} PROPERTIES INTERPROCEDURAL_OPTIMIZATION_RELEASE ON)
    endif()
endfunction()

function(ivp_configure_x87_arithmetic target)
    if(NOT TARGET libx87::x87)
        if(IVP_INSTALL)
            set(LIBX87_INSTALL ON)
        endif()
        add_subdirectory("${IVP_DIR}/third_party/libx87"
            "${CMAKE_CURRENT_BINARY_DIR}/libx87")
    endif()
    add_library(${target} STATIC
        "${IVP_DIR}/ivp_utility/ivu_x87.cxx"
        "${IVP_DIR}/ivp_utility/ivu_fpu.cxx")
    target_link_libraries(${target} PUBLIC libx87::x87)
    target_include_directories(${target} PUBLIC
        $<BUILD_INTERFACE:${IVP_DIR}/ivp_utility>
        $<INSTALL_INTERFACE:include/ivp>)
    target_compile_features(${target} PRIVATE cxx_std_11)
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
        IVP_X87_ARITHMETIC_TRANSCENDENTAL=${IVP_X87_ARITHMETIC_TRANSCENDENTAL_VALUE})
    ivp_configure_certificates(${target})
    set_target_properties(${target} PROPERTIES
        POSITION_INDEPENDENT_CODE ON
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON)

    include(CheckIPOSupported)
    check_ipo_supported(RESULT supported LANGUAGES CXX)
    set(IVP_X87_IPO_SUPPORTED "${supported}" CACHE INTERNAL
        "Compiler support for numerical interprocedural optimization")
    ivp_enable_numerical_ipo(${target})
endfunction()
