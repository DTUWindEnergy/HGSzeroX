# SPDX-FileCopyrightText: 2020 Thibaut Vidal
# SPDX-FileCopyrightText: 2026 Technical University of Denmark
# SPDX-License-Identifier: MIT
# Derived from HGS-CVRP: https://github.com/vidalt/HGS-CVRP

cmake_minimum_required(VERSION 3.20)
project(HGSzeroX_cpp)
# C++23, restricted to what GCC 13+, MSVC and Apple Clang (Xcode 16+) all provide
set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

set(
        src_files
        src/Autotune.cpp
        src/Blockmap.cpp
        src/Genetic.cpp
        src/GeneticParallel.cpp
        src/Individual.cpp
        src/LinkBits.cpp
        src/LocalSearch.cpp
        src/Params.cpp
        src/Population.cpp
        src/Pricing.cpp
        src/Split.cpp
        src/Solve.cpp)

set(
        public_headers
        include/hgszerox/Autotune.h
        include/hgszerox/Blockmap.h
        include/hgszerox/Genetic.h
        include/hgszerox/Individual.h
        include/hgszerox/LinkBits.h
        include/hgszerox/LocalSearch.h
        include/hgszerox/Params.h
        include/hgszerox/Population.h
        include/hgszerox/Pricing.h
        include/hgszerox/Split.h
        include/hgszerox/Solve.h)

if (MSVC)
	set(CMAKE_WINDOWS_EXPORT_ALL_SYMBOLS ON)
endif (MSVC)

find_package(Threads REQUIRED)

# Linting (see CONTRIBUTING.md): extra compiler warnings, on by default only when this project is built on
# its own (not for the Python package); warnings as errors; and clang-tidy, configured by the .clang-tidy file at
# the root of the repository, run on every file compiled. hgszerox_lint(target) applies them to a target.
if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(HGSZEROX_IS_TOP_LEVEL ON)
else()
    set(HGSZEROX_IS_TOP_LEVEL OFF)
endif()
option(HGSZEROX_WARNINGS "Compile with extra warnings" ${HGSZEROX_IS_TOP_LEVEL})
option(HGSZEROX_WERROR "Treat compiler warnings as errors" OFF)
option(HGSZEROX_CLANG_TIDY "Run clang-tidy on every file compiled" OFF)
# compile_commands.json, for running clang-tidy (run-clang-tidy -p <build dir>) and for editors
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(hgszerox_lint INTERFACE)
if(HGSZEROX_WARNINGS)
    if(MSVC)
        target_compile_options(hgszerox_lint INTERFACE /W4)
    else()
        # Designated initializers leave out the fields that keep their defaults, hence no missing-field-initializers
        target_compile_options(hgszerox_lint INTERFACE
            -Wall -Wextra -Wpedantic -Wno-missing-field-initializers -Wnon-virtual-dtor -Woverloaded-virtual
            -Wcast-align -Wnull-dereference -Wformat=2 -Wimplicit-fallthrough -Wmisleading-indentation
            -Wdouble-promotion)
        if(CMAKE_CXX_COMPILER_ID STREQUAL "GNU")
            target_compile_options(hgszerox_lint INTERFACE -Wduplicated-cond -Wduplicated-branches -Wlogical-op)
        endif()
    endif()
endif()
if(HGSZEROX_WERROR)
    target_compile_options(hgszerox_lint INTERFACE $<IF:$<CXX_COMPILER_ID:MSVC>,/WX,-Werror>)
endif()
if(HGSZEROX_CLANG_TIDY)
    find_program(HGSZEROX_CLANG_TIDY_EXE NAMES clang-tidy REQUIRED)
endif()

function(hgszerox_lint target)
    target_link_libraries(${target} PRIVATE hgszerox_lint)
    if(HGSZEROX_CLANG_TIDY)
        # The compile commands may hold warning options of GCC that clang-tidy does not know
        set_target_properties(${target} PROPERTIES
            CXX_CLANG_TIDY "${HGSZEROX_CLANG_TIDY_EXE};--extra-arg=-Wno-unknown-warning-option")
    endif()
endfunction()

# Verifies the pricing of every move of the local search against a recomputation of the cost (slow)
option(HGS_CHECK_MOVES "Check every move of the local search" OFF)
if (HGS_CHECK_MOVES)
    add_compile_definitions(HGS_CHECK_MOVES)
endif ()

# xxHash, used header-only, is vendored in third_party/xxhash; packagers may take it from the system instead
option(HGSZEROX_SYSTEM_XXHASH "Use the xxhash.h of the system rather than the vendored one" OFF)
if(HGSZEROX_SYSTEM_XXHASH)
    find_path(HGSZEROX_XXHASH_INCLUDE_DIR xxhash.h REQUIRED)
else()
    set(HGSZEROX_XXHASH_INCLUDE_DIR ${CMAKE_CURRENT_SOURCE_DIR}/third_party/xxhash)
endif()

# The x86-64 baseline has no popcount instruction, so GCC and Clang make std::popcount a library call there, which
# makes the population's diversity distances (LinkBits::hammingDistance) about five times slower. Every x86-64 CPU
# since 2008 (Intel Nehalem, AMD K10) has it; MSVC's std::popcount checks for it at run time, and ARM64 has its own.
option(HGSZEROX_POPCNT "On x86-64 with GCC or Clang, compile for CPUs with the popcount instruction" ON)
if(HGSZEROX_POPCNT AND NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$"
        AND NOT CMAKE_OSX_ARCHITECTURES MATCHES "arm64")
    set(HGSZEROX_POPCNT_OPTIONS -mpopcnt)
endif()

# object to be used by both static and shared (compile only once)
add_library(objlib OBJECT ${src_files})
set_property(TARGET objlib PROPERTY POSITION_INDEPENDENT_CODE 1)
target_link_libraries(objlib PUBLIC Threads::Threads)
# PUBLIC, so that the inline functions of the headers are compiled alike in every target that includes them
target_compile_options(objlib PUBLIC ${HGSZEROX_POPCNT_OPTIONS})
hgszerox_lint(objlib)
target_include_directories(objlib
    PRIVATE
        ${HGSZEROX_XXHASH_INCLUDE_DIR}
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/hgszerox>
        $<INSTALL_INTERFACE:include>)

# runtime library
add_library(lib SHARED $<TARGET_OBJECTS:objlib>)
set_target_properties(lib PROPERTIES OUTPUT_NAME hgszerox)
target_link_libraries(lib PUBLIC Threads::Threads)
target_compile_options(lib PUBLIC ${HGSZEROX_POPCNT_OPTIONS})
target_include_directories(lib
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/hgszerox>
        $<INSTALL_INTERFACE:include>)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    # We're in the root, build everything
    # static library
    add_library(lib_static STATIC $<TARGET_OBJECTS:objlib>)
    target_link_libraries(lib_static PUBLIC Threads::Threads)
    target_compile_options(lib_static PUBLIC ${HGSZEROX_POPCNT_OPTIONS})
    set_target_properties(lib_static PROPERTIES OUTPUT_NAME hgszerox_static)
    target_include_directories(lib_static
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/hgszerox>
            $<INSTALL_INTERFACE:include>)

    include(CTest)

    # Test Library (C++ interface)
    add_subdirectory(tests/)
    add_test(NAME       lib_test_cpp
             COMMAND    lib_test_cpp)

    # Install
    install(TARGETS lib
            DESTINATION lib)
    install(FILES ${public_headers}
            DESTINATION include/hgszerox)
    install(FILES third_party/xxhash/LICENSE
            DESTINATION share/licenses/hgszerox
            RENAME xxHash-LICENSE)
endif()
