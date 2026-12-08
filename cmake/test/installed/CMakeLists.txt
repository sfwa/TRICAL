cmake_minimum_required(VERSION 3.10)
project(trical_installed_consumer LANGUAGES C)

find_package(TRICAL REQUIRED CONFIG)

if(TRICAL_VERSION_PRERELEASE STREQUAL "")
    find_package(TRICAL ${TRICAL_VERSION_MAJOR}.${TRICAL_VERSION_MINOR} REQUIRED CONFIG)
else()
    # A pre-release must not satisfy a request for its own release version.
    find_package(TRICAL ${TRICAL_VERSION} QUIET CONFIG)
    if(TRICAL_FOUND)
        message(FATAL_ERROR "Pre-release ${TRICAL_VERSION}-${TRICAL_VERSION_PRERELEASE} must not satisfy find_package(TRICAL ${TRICAL_VERSION})")
    endif()
    find_package(TRICAL REQUIRED CONFIG)
endif()

add_executable(consumer_installed_static ../main.c)
target_link_libraries(consumer_installed_static PRIVATE TRICAL::TRICALstatic)

enable_testing()
add_test(NAME consumer_installed_static COMMAND consumer_installed_static)

if(TARGET TRICAL::TRICAL)
    add_executable(consumer_installed_shared ../main.c)
    target_link_libraries(consumer_installed_shared PRIVATE TRICAL::TRICAL)
    add_test(NAME consumer_installed_shared COMMAND consumer_installed_shared)
endif()
