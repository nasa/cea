
add_library(cea_abort_support STATIC cea_abort_support.c)
target_include_directories(cea_abort_support PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)

add_installed_library(cea_bindc SHARED bindc.F90 cea_recovery.c cea_abort_support.c)
#include(../cmake/CompilerFlags.cmake)
project_enable_fortran_std(cea_bindc)
target_link_libraries(cea_bindc
    PRIVATE
        cea::core
        fbasics::core
)
target_include_directories(cea_bindc PUBLIC $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>)
install(FILES cea.h cea_enum.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/cea/bindc)

target_link_libraries(cea PRIVATE cea_abort_support)
if(TARGET cea_core_test)
    target_link_libraries(cea_core_test cea_abort_support)
endif()
if(TARGET fb_core_test)
    target_link_libraries(fb_core_test cea_abort_support)
endif()
if(WIN32)
    # on windows, several dll either need to be installed on the target
    # machine, or they need to be statically linked. linking seemed easier than
    # finding the path to the various DLLs and installing them.
    # If the intel compilers are used, static link the intel runtime
    # The appropriate intel flags are different on linux and windows, because

    if (CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" OR CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
        target_link_options(cea_bindc
                            PRIVATE "-libs:static")
        set_target_properties(cea_bindc PROPERTIES
            WINDOWS_EXPORT_ALL_SYMBOLS ON
            PREFIX ""
            MSVC_RUNTIME_LIBRARY "MultiThreaded"
        )
    else()
        target_link_options(cea_bindc
                            PRIVATE "-static-libgfortran"
                            PRIVATE "-static-libgcc"
                            PRIVATE "-static-libquadmath")
    endif()
elseif (CMAKE_Fortran_COMPILER_ID STREQUAL "IntelLLVM" OR CMAKE_Fortran_COMPILER_ID STREQUAL "Intel")
    target_link_options(cea_bindc
                        PRIVATE "-static-intel")
endif()

if (CEA_BUILD_TESTING)

    add_executable(cea_bindc_reactant_temperature_range tests/reactant_temperature_range.c)
    target_link_libraries(cea_bindc_reactant_temperature_range PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_reactant_temperature_range
        COMMAND cea_bindc_reactant_temperature_range
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_solver_opts_validation tests/solver_opts_validation.c)
    target_link_libraries(cea_bindc_solver_opts_validation PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_solver_opts_validation
        COMMAND cea_bindc_solver_opts_validation
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex1 samples/rp1311_example1.c)
    target_link_libraries(cea_bindc_rp1311_ex1 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex1
        COMMAND cea_bindc_rp1311_ex1
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex2 samples/rp1311_example2.c)
    target_link_libraries(cea_bindc_rp1311_ex2 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex2
        COMMAND cea_bindc_rp1311_ex2
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex3 samples/rp1311_example3.c)
    target_link_libraries(cea_bindc_rp1311_ex3 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex3
        COMMAND cea_bindc_rp1311_ex3
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex5 samples/rp1311_example5.c)
    target_link_libraries(cea_bindc_rp1311_ex5 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex5
        COMMAND cea_bindc_rp1311_ex5
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex6 samples/rp1311_example6.c)
    target_link_libraries(cea_bindc_rp1311_ex6 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex6
        COMMAND cea_bindc_rp1311_ex6
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex7 samples/rp1311_example7.c)
    target_link_libraries(cea_bindc_rp1311_ex7 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex7
        COMMAND cea_bindc_rp1311_ex7
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex8 samples/rp1311_example8.c)
    target_link_libraries(cea_bindc_rp1311_ex8 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex8
        COMMAND cea_bindc_rp1311_ex8
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_rp1311_ex9 samples/rp1311_example9.c)
    target_link_libraries(cea_bindc_rp1311_ex9 PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_rp1311_ex9
        COMMAND cea_bindc_rp1311_ex9
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

    add_executable(cea_bindc_shock_last_valid samples/shock_last_valid.c)
    target_link_libraries(cea_bindc_shock_last_valid PRIVATE cea::bindc)
    add_test(
        NAME cea_bindc_shock_last_valid
        COMMAND cea_bindc_shock_last_valid
        WORKING_DIRECTORY ${PROJECT_SOURCE_DIR}
    )

endif()
