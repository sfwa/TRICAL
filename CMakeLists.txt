cmake_minimum_required(VERSION 3.10)

# When included as an ESP-IDF component (via idf_component.yml, components/, or
# EXTRA_COMPONENT_DIRS), register with idf_component_register() and return before
# defining standalone CMake project/install targets. Guard on COMPONENT_DIR matching
# this directory so add_subdirectory() from another ESP-IDF component still gets the
# standard CMake library targets below.
if(ESP_PLATFORM AND DEFINED COMPONENT_DIR)
    get_filename_component(_trical_comp_dir "${COMPONENT_DIR}" REALPATH)
    get_filename_component(_trical_cur_dir "${CMAKE_CURRENT_LIST_DIR}" REALPATH)
    if(_trical_comp_dir STREQUAL _trical_cur_dir)
        idf_component_register(
            SRCS "src/TRICAL.c" "src/fit.c"
            INCLUDE_DIRS "include"
            PRIV_INCLUDE_DIRS "src"
        )
        if(NOT CMAKE_BUILD_EARLY_EXPANSION)
            set_target_properties(${COMPONENT_LIB} PROPERTIES
                C_STANDARD 99
                C_STANDARD_REQUIRED ON
                C_EXTENSIONS OFF)
            target_compile_options(${COMPONENT_LIB} PRIVATE
                -Wall -Wextra -Wpedantic -Wshadow -Wconversion
                -Wdouble-promotion -Wstrict-prototypes -Wmissing-prototypes
                -Wcast-qual)
            if(CONFIG_TRICAL_WIDE_DOUBLE)
                target_compile_definitions(${COMPONENT_LIB} PUBLIC TRICAL_WIDE_TYPE=double)
            endif()
            if(CONFIG_TRICAL_NO_LIBM)
                target_compile_definitions(${COMPONENT_LIB} PRIVATE TRICAL_NO_LIBM=1)
            endif()
            if(CONFIG_TRICAL_DISABLE_ASSERTS)
                target_compile_definitions(${COMPONENT_LIB} PRIVATE NDEBUG)
            endif()
        endif()
        return()
    endif()
endif()

# The version is written once, in include/TRICAL.h.
include(${CMAKE_CURRENT_LIST_DIR}/cmake/ReadVersion.cmake)
read_version(${CMAKE_CURRENT_LIST_DIR}/include/TRICAL.h TRICAL trical_version trical_version_prerelease)
project(TRICAL VERSION ${trical_version} LANGUAGES C)

include(GNUInstallDirs)

# Floating-point type used for the running sums and the fit; see TRICAL.h.
set(TRICAL_WIDE_TYPE "float" CACHE STRING
    "Floating-point type for TRICAL's running sums and fit (float or double)")
option(TRICAL_WARNINGS_AS_ERRORS "Treat compiler warnings as errors" OFF)
option(TRICAL_DISABLE_ASSERTS
    "Define NDEBUG on targets to match flight/release assertion behavior" OFF)
option(TRICAL_NO_LIBM
    "Build without <math.h> or libm dependency (uses built-in IEEE-754 sqrt)"
    OFF)

set(_trical_standalone OFF)
if(CMAKE_SOURCE_DIR STREQUAL CMAKE_CURRENT_SOURCE_DIR)
    set(_trical_standalone ON)
endif()
set(_trical_default_shared ON)
set(_trical_default_tests ${_trical_standalone})
set(_trical_default_install ${_trical_standalone})
if(CMAKE_CROSSCOMPILING OR CMAKE_SYSTEM_NAME STREQUAL "Generic")
    set(_trical_default_shared OFF)
    set(_trical_default_tests OFF)
    set(_trical_default_install OFF)
endif()
option(TRICAL_BUILD_SHARED "Build the TRICAL shared library"
    ${_trical_default_shared})
option(TRICAL_BUILD_TESTS "Build the unit tests and benchmark"
    ${_trical_default_tests})
option(TRICAL_INSTALL "Generate install rules and a TRICAL CMake package"
    ${_trical_default_install})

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
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
        PRIVATE
            ${CMAKE_CURRENT_SOURCE_DIR}/src)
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
    if(NOT TRICAL_WIDE_TYPE STREQUAL "float")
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

set(_trical_install_targets TRICALstatic)

if(TRICAL_BUILD_SHARED)
    add_library(TRICAL SHARED ${TRICAL_SOURCES})
    add_library(TRICAL::TRICAL ALIAS TRICAL)
    trical_configure(TRICAL)
    # The public functions carry no export annotations.
    set_target_properties(TRICAL PROPERTIES
        WINDOWS_EXPORT_ALL_SYMBOLS ON
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR})
    list(APPEND _trical_install_targets TRICAL)
endif()

add_library(TRICALstatic STATIC ${TRICAL_SOURCES})
add_library(TRICAL::TRICALstatic ALIAS TRICALstatic)
trical_configure(TRICALstatic)

if(TRICAL_INSTALL)
    include(CMakePackageConfigHelpers)
    install(TARGETS ${_trical_install_targets}
        EXPORT TRICALTargets
        ARCHIVE DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        LIBRARY DESTINATION "${CMAKE_INSTALL_LIBDIR}"
        RUNTIME DESTINATION "${CMAKE_INSTALL_BINDIR}")
    install(FILES include/TRICAL.h DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}")
    install(FILES LICENSE DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/TRICAL")

    set(trical_cmake_dir "${CMAKE_INSTALL_LIBDIR}/cmake/TRICAL")
    install(EXPORT TRICALTargets
        NAMESPACE TRICAL::
        DESTINATION "${trical_cmake_dir}")
    configure_package_config_file(cmake/TRICALConfig.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALConfig.cmake"
        INSTALL_DESTINATION "${trical_cmake_dir}")
    # Compiled C99 libraries are architecture-specific, so do not mark ARCH_INDEPENDENT.
    write_basic_package_version_file(
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALBasicConfigVersion.cmake"
        VERSION "${PROJECT_VERSION}"
        COMPATIBILITY SameMajorVersion)
    # A pre-release does not pass for its release (cmake/ConfigVersion.cmake.in).
    set(package_name TRICAL)
    set(package_version "${PROJECT_VERSION}")
    set(package_prerelease "${trical_version_prerelease}")
    configure_file(cmake/ConfigVersion.cmake.in
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALConfigVersion.cmake"
        @ONLY)
    install(FILES
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALConfig.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALBasicConfigVersion.cmake"
        "${CMAKE_CURRENT_BINARY_DIR}/TRICALConfigVersion.cmake"
        DESTINATION "${trical_cmake_dir}")
endif()

if(TRICAL_BUILD_TESTS)
    enable_testing()
    add_subdirectory(test)
endif()
