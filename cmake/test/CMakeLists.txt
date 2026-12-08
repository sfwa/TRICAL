cmake_minimum_required(VERSION 3.10)
project(trical_consumer LANGUAGES C)

add_subdirectory(../.. trical)

add_executable(consumer_static main.c)
target_link_libraries(consumer_static PRIVATE TRICAL::TRICALstatic)

enable_testing()
add_test(NAME consumer_static COMMAND consumer_static)

if(TARGET TRICAL::TRICAL)
    add_executable(consumer_shared main.c)
    target_link_libraries(consumer_shared PRIVATE TRICAL::TRICAL)
    add_test(NAME consumer_shared COMMAND consumer_shared)
endif()
