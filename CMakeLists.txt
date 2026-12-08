cmake_minimum_required(VERSION 3.10)
project(TRICAL VERSION 2.0.0 LANGUAGES C)

# Floating-point type used for the running sums and the fit; see TRICAL.h.
set(TRICAL_WIDE_TYPE "double" CACHE STRING
    "Floating-point type for TRICAL's running sums and fit (double or float)")
option(TRICAL_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(TRICAL_DISABLE_ASSERTS
    "Define NDEBUG on targets to match flight/release assertion behavior" OFF)
option(TRICAL_NO_LIBM
    "Build without <math.h> or libm dependency (uses built-in IEEE-754 sqrt)"
    OFF)

set(_trical_default_shared ON)
set(_trical_default_tests ON)
if(CMAKE_CROSSCOMPILING OR CMAKE_SYSTEM_NAME STREQUAL "Generic")
    set(_trical_default_shared OFF)
    set(_trical_default_tests OFF)
endif()
option(TRICAL_BUILD_SHARED "Build the TRICAL shared library"
    ${_trical_default_shared})
option(TRICAL_BUILD_TESTS "Build the unit tests and benchmark"
    ${_trical_default_tests})

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

set(TRICAL_SOURCES src/TRICAL.c src/fit.c)

if(CMAKE_C_COMPILER_ID MATCHES "GNU|Clang")
    set(TRICAL_WARNINGS -Wall -Wextra -Wpedantic -Wshadow -Wconversion
        -Wdouble-promotion -Wstrict-prototypes -Wmissing-prototypes
        -Wcast-qual)
    if(TRICAL_WARNINGS_AS_ERRORS)
        list(APPEND TRICAL_WARNINGS -Werror)
    endif()
endif()

function(trical_configure target)
    target_include_directories(${target}
        PUBLIC include
        PRIVATE src)
    set_target_properties(${target} PROPERTIES
        C_STANDARD 99
        C_STANDARD_REQUIRED ON
        C_EXTENSIONS OFF)
    if(NOT (CMAKE_CROSSCOMPILING OR CMAKE_SYSTEM_NAME STREQUAL "Generic"))
        set_target_properties(${target} PROPERTIES
            POSITION_INDEPENDENT_CODE ON)
    endif()
    target_compile_options(${target} PRIVATE ${TRICAL_WARNINGS})
    # The library and its users must agree on the layout of the instance.
    if(NOT TRICAL_WIDE_TYPE STREQUAL "double")
        target_compile_definitions(${target}
            PUBLIC TRICAL_WIDE_TYPE=${TRICAL_WIDE_TYPE})
    endif()
    if(TRICAL_DISABLE_ASSERTS)
        target_compile_definitions(${target} PRIVATE NDEBUG)
    endif()
    if(TRICAL_NO_LIBM)
        target_compile_definitions(${target} PRIVATE TRICAL_NO_LIBM=1)
    elseif(UNIX AND NOT CMAKE_SYSTEM_NAME STREQUAL "Generic")
        target_link_libraries(${target} PUBLIC m)
    endif()
endfunction()

if(TRICAL_BUILD_SHARED)
    add_library(TRICAL SHARED ${TRICAL_SOURCES})
    trical_configure(TRICAL)
    # The public functions carry no export annotations.
    set_target_properties(TRICAL PROPERTIES WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif()

add_library(TRICALstatic STATIC ${TRICAL_SOURCES})
trical_configure(TRICALstatic)

if(TRICAL_BUILD_TESTS)
    enable_testing()
    add_subdirectory(test)
endif()
