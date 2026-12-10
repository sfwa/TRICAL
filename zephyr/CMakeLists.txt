# SPDX-License-Identifier: MIT

if(CONFIG_SFWA_TRICAL)
    zephyr_include_directories(../include)
    if(CONFIG_SFWA_TRICAL_WIDE_DOUBLE)
        # Consumers and library TUs must agree on sizeof(TRICAL_instance_t).
        zephyr_compile_definitions(TRICAL_WIDE_TYPE=double)
    endif()

    zephyr_library_named(sfwa_trical)
    zephyr_library_include_directories(../src)
    zephyr_library_sources(
        ../src/TRICAL.c
        ../src/fit.c
    )
    if(CONFIG_SFWA_TRICAL_NO_LIBM)
        zephyr_library_compile_definitions(TRICAL_NO_LIBM=1)
    endif()
    if(CONFIG_SFWA_TRICAL_DISABLE_ASSERTS)
        zephyr_library_compile_definitions(NDEBUG)
    endif()
endif()
