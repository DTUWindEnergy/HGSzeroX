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

# Verifies the pricing of every move of the local search against a recomputation of the cost (slow)
option(HGS_CHECK_MOVES "Check every move of the local search" OFF)
if (HGS_CHECK_MOVES)
    add_compile_definitions(HGS_CHECK_MOVES)
endif ()

# object to be used by both static and shared (compile only once)
add_library(objlib OBJECT ${src_files})
set_property(TARGET objlib PROPERTY POSITION_INDEPENDENT_CODE 1)
target_link_libraries(objlib PUBLIC Threads::Threads)
target_include_directories(objlib
    PRIVATE
        ${CMAKE_CURRENT_SOURCE_DIR}/third_party/xxhash
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include/hgszerox>
        $<INSTALL_INTERFACE:include>)

# runtime library
add_library(lib SHARED $<TARGET_OBJECTS:objlib>)
set_target_properties(lib PROPERTIES OUTPUT_NAME hgszerox)
target_link_libraries(lib PUBLIC Threads::Threads)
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
