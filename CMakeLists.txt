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

file(GLOB SOURCES "src/*.cc")

add_executable(aliqueit ${SOURCES})
target_link_libraries(aliqueit ${GMP_LIBRARY})

if(BUILD_TESTING)
    add_executable(aliqueit_unit_tests
        tests/unit_tests.cc
        src/cfg.cc
        src/misc.cc
    )
    target_include_directories(aliqueit_unit_tests PRIVATE "${PROJECT_SOURCE_DIR}/src")
    add_test(NAME aliqueit_unit_tests COMMAND aliqueit_unit_tests)
    set_tests_properties(aliqueit_unit_tests PROPERTIES LABELS "unit")
endif()
