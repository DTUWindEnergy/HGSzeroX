# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT

cmake_minimum_required(VERSION 3.20)

set(CMAKE_INSTALL_PREFIX ${CMAKE_SOURCE_DIR} CACHE PATH "install prefix" FORCE)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

# std::format of floating-point values needs macOS 13.3. Builds from the sdist inherit the deployment
# target of the Python interpreter, often older, so it is raised to the oldest macOS supported.
if(CMAKE_HOST_APPLE)  # APPLE is only defined after project()
    if(NOT CMAKE_OSX_DEPLOYMENT_TARGET AND DEFINED ENV{MACOSX_DEPLOYMENT_TARGET})
        set(CMAKE_OSX_DEPLOYMENT_TARGET "$ENV{MACOSX_DEPLOYMENT_TARGET}")
    endif()
    if(NOT CMAKE_OSX_DEPLOYMENT_TARGET OR CMAKE_OSX_DEPLOYMENT_TARGET VERSION_LESS 14.0)
        set(CMAKE_OSX_DEPLOYMENT_TARGET 14.0 CACHE STRING "Minimum macOS version" FORCE)
    endif()
endif()

project(
    ${SKBUILD_PROJECT_NAME}
    VERSION ${SKBUILD_PROJECT_VERSION}
    LANGUAGES CXX
)

# Same standard as cpp/CMakeLists.txt, which also builds on its own for the C++ tests
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

add_subdirectory(cpp EXCLUDE_FROM_ALL)

find_package(Python REQUIRED COMPONENTS Interpreter Development.Module)
execute_process(
  COMMAND "${Python_EXECUTABLE}" -m nanobind --cmake_dir
  OUTPUT_STRIP_TRAILING_WHITESPACE
  OUTPUT_VARIABLE nanobind_ROOT
  ERROR_QUIET
  RESULT_VARIABLE nanobind_exit_code
)
if(NOT nanobind_exit_code EQUAL 0)
  unset(nanobind_ROOT)
endif()
find_package(nanobind CONFIG REQUIRED)

# FREE_THREADED declares the module safe without the GIL on free-threaded CPython
# (ignored on regular builds): the solver keeps no shared state, so concurrent
# solves are independent, and results are read-only once returned.
nanobind_add_module(_core FREE_THREADED src/hgszerox/_core.cpp)
hgszerox_lint(_core)
if(HGSZEROX_WARNINGS AND NOT MSVC)
    # nanobind's ndarray.h casts byte pointers to the element type, which Clang reports as raising the alignment
    # (a property of the source, so that it comes after the -Wcast-align of hgszerox_lint)
    set_source_files_properties(src/hgszerox/_core.cpp PROPERTIES COMPILE_OPTIONS -Wno-cast-align)
endif()
target_link_libraries(_core PRIVATE objlib)

install(TARGETS _core LIBRARY DESTINATION hgszerox)
