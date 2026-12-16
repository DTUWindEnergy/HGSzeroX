# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

cmake_minimum_required(VERSION 3.20)
project(HGS_Test_cpp)

# The test instances are written as C++ from tests/instances by a Python script, whose interpreter must have
# numpy (pass -DPython_EXECUTABLE=... to choose it)
find_package(Python REQUIRED COMPONENTS Interpreter)
set(INSTANCES_DIR ${CMAKE_CURRENT_SOURCE_DIR}/../../tests/instances)
file(GLOB INSTANCE_FILES CONFIGURE_DEPENDS ${INSTANCES_DIR}/*.npz)
add_custom_command(
    OUTPUT ${CMAKE_CURRENT_BINARY_DIR}/instances.cpp
    COMMAND ${Python_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/instances_to_cpp.py
            ${CMAKE_CURRENT_BINARY_DIR}/instances.cpp ${INSTANCES_DIR}
    DEPENDS ${CMAKE_CURRENT_SOURCE_DIR}/instances_to_cpp.py ${INSTANCES_DIR}/manifest.json ${INSTANCE_FILES}
    COMMENT "Writing the test instances as C++"
    VERBATIM)

# Generated data, not linted (SKIP_LINTING needs CMake 3.27, older versions lint it too)
set_source_files_properties(${CMAKE_CURRENT_BINARY_DIR}/instances.cpp PROPERTIES SKIP_LINTING ON)

add_executable(lib_test_cpp test.cpp ${CMAKE_CURRENT_BINARY_DIR}/instances.cpp)
hgszerox_lint(lib_test_cpp)
target_include_directories(lib_test_cpp PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})

IF (NOT WIN32)
  target_link_libraries(lib_test_cpp PRIVATE m)
ENDIF()
target_link_libraries(lib_test_cpp PRIVATE lib_static)
