cmake_minimum_required(VERSION 3.1)
project(aliqueit)

include(CTest)

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${PROJECT_SOURCE_DIR}/modules")
set(CMAKE_PREFIX_PATH ${PROJECT_SOURCE_DIR}/3rdParty)

find_package(GMP REQUIRED)
message(STATUS "GMP library found.")
message(STATUS "GMP include dir is: ${GMP_INCLUDE_DIR}")
message(STATUS "GMP library is: ${GMP_LIBRARY}")

link_directories(${GMP_LIBRARY})
include_directories(${GMP_INCLUDE_DIR})

add_library(aliqueit_core
    src/aliqueit.cc
    src/cfg.cc
    src/misc.cc
)
target_include_directories(aliqueit_core PUBLIC "${PROJECT_SOURCE_DIR}/src")
target_link_libraries(aliqueit_core PUBLIC ${GMP_LIBRARY})

add_executable(aliqueit src/main.cc)
target_link_libraries(aliqueit aliqueit_core)

if(BUILD_TESTING)
    add_executable(aliqueit_unit_tests tests/unit_tests.cc)
    target_link_libraries(aliqueit_unit_tests aliqueit_core)
    set(ALIQUEIT_TEST_WORK_DIR "${CMAKE_CURRENT_BINARY_DIR}/unit_test_work")
    file(MAKE_DIRECTORY "${ALIQUEIT_TEST_WORK_DIR}")
    add_test(NAME aliqueit_unit_tests
        COMMAND aliqueit_unit_tests "${PROJECT_SOURCE_DIR}/tests/fixtures"
    )
    set_tests_properties(aliqueit_unit_tests PROPERTIES
        LABELS "unit"
        WORKING_DIRECTORY "${ALIQUEIT_TEST_WORK_DIR}"
    )
endif()
