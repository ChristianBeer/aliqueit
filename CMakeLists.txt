cmake_minimum_required(VERSION 3.13)
project(aliqueit)

include(CTest)
option(ALIQUEIT_INTERRUPT_TESTS "Enable POSIX interruption tests" OFF)

if(ALIQUEIT_INTERRUPT_TESTS AND (NOT BUILD_TESTING OR NOT UNIX))
    message(FATAL_ERROR "Interruption tests require BUILD_TESTING and a POSIX platform")
endif()

set(CMAKE_MODULE_PATH ${CMAKE_MODULE_PATH} "${PROJECT_SOURCE_DIR}/modules")
set(CMAKE_PREFIX_PATH "${PROJECT_SOURCE_DIR}/3rdParty" ${CMAKE_PREFIX_PATH})

find_package(GMP REQUIRED)
find_package(CURL REQUIRED)
message(STATUS "GMP library found.")
message(STATUS "GMP include dir is: ${GMP_INCLUDE_DIR}")
message(STATUS "GMP library is: ${GMP_LIBRARY}")

link_directories(${GMP_LIBRARY})
include_directories(${GMP_INCLUDE_DIR})

add_library(aliqueit_core
    src/aliqueit.cc
    src/cfg.cc
    src/misc.cc
    src/sequence_state.cc
    src/factordb.cc
)
target_compile_features(aliqueit_core PUBLIC cxx_std_11)
target_include_directories(aliqueit_core PUBLIC "${PROJECT_SOURCE_DIR}/src"
    PRIVATE "${PROJECT_SOURCE_DIR}/third_party")
target_link_libraries(aliqueit_core PUBLIC ${GMP_LIBRARY} CURL::libcurl)

add_executable(aliqueit src/main.cc)
target_link_libraries(aliqueit aliqueit_core)

if(BUILD_TESTING)
    add_executable(aliqueit_unit_tests tests/unit_tests.cc)
    target_link_libraries(aliqueit_unit_tests aliqueit_core)
    add_dependencies(aliqueit_unit_tests aliqueit)
    set(ALIQUEIT_TEST_WORK_DIR "${CMAKE_CURRENT_BINARY_DIR}/unit_test_work")
    file(MAKE_DIRECTORY "${ALIQUEIT_TEST_WORK_DIR}")
    add_test(NAME aliqueit_unit_tests
        COMMAND aliqueit_unit_tests "${PROJECT_SOURCE_DIR}/tests/fixtures"
    )
    set_tests_properties(aliqueit_unit_tests PROPERTIES
        LABELS "unit"
        WORKING_DIRECTORY "${ALIQUEIT_TEST_WORK_DIR}"
    )
    add_executable(aliqueit_factordb_tests tests/factordb_tests.cc)
    target_include_directories(aliqueit_factordb_tests PRIVATE "${PROJECT_SOURCE_DIR}/third_party")
    target_link_libraries(aliqueit_factordb_tests aliqueit_core)
    set(ALIQUEIT_FACTORDB_TEST_WORK_DIR "${CMAKE_CURRENT_BINARY_DIR}/factordb_test_work")
    file(MAKE_DIRECTORY "${ALIQUEIT_FACTORDB_TEST_WORK_DIR}")
    add_test(NAME aliqueit_factordb_tests COMMAND aliqueit_factordb_tests)
    set_tests_properties(aliqueit_factordb_tests PROPERTIES
        LABELS "unit"
        TIMEOUT 20
        WORKING_DIRECTORY "${ALIQUEIT_FACTORDB_TEST_WORK_DIR}"
    )
    if(ALIQUEIT_INTERRUPT_TESTS)
        if(CMAKE_VERSION VERSION_LESS 3.12)
            find_package(PythonInterp 3.6 REQUIRED)
            set(ALIQUEIT_PYTHON_EXECUTABLE "${PYTHON_EXECUTABLE}")
        else()
            find_package(Python3 3.6 COMPONENTS Interpreter REQUIRED)
            set(ALIQUEIT_PYTHON_EXECUTABLE "${Python3_EXECUTABLE}")
        endif()
        add_test(NAME aliqueit_interrupt_test
            COMMAND "${ALIQUEIT_PYTHON_EXECUTABLE}" "${PROJECT_SOURCE_DIR}/tests/interrupt_test.py"
                "$<TARGET_FILE:aliqueit>"
        )
        set_tests_properties(aliqueit_interrupt_test PROPERTIES
            LABELS "interrupt"
            TIMEOUT 45
        )
    endif()
endif()
