cmake_minimum_required(VERSION 3.15)
project(HGS_CVRP)
set(CMAKE_CXX_STANDARD 17)

set(
        src_files
        Program/Genetic.cpp
        Program/GeneticParallel.cpp
        Program/Individual.cpp
        Program/LocalSearch.cpp
        Program/Params.cpp
        Program/Population.cpp
        Program/Split.cpp
        Program/Solve.cpp
        Program/AlgorithmParameters.cpp)

set(
        public_headers
        Program/AlgorithmParameters.h
        Program/CircleSector.h
        Program/Genetic.h
        Program/Individual.h
        Program/LinkBits.h
        Program/LocalSearch.h
        Program/Params.h
        Program/Population.h
        Program/Split.h
        Program/Solve.h
        Program/ThreadCpuTimer.h)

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

# runtime library
add_library(lib SHARED $<TARGET_OBJECTS:objlib>)
set_target_properties(lib PROPERTIES OUTPUT_NAME hgscvrp)
target_link_libraries(lib PUBLIC Threads::Threads)
target_include_directories(lib
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Program>
        $<INSTALL_INTERFACE:include>)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    # We're in the root, build everything
    # static library
    add_library(lib_static STATIC $<TARGET_OBJECTS:objlib>)
    target_link_libraries(lib_static PUBLIC Threads::Threads)
    # if static and runtime libraries use name "hgscvrp", MSVC will overwrite one
    # of them, because both STATIC and SHARED builds create "hgscvrp.lib"
    set_target_properties(lib_static PROPERTIES OUTPUT_NAME hgscvrp_static)
    target_include_directories(lib_static
        PUBLIC
            $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/Program>
            $<INSTALL_INTERFACE:include>)

    include(CTest)

    # Test Library (C++ interface)
    add_subdirectory(Test/Test-cpp/)
    add_test(NAME       lib_test_cpp
             COMMAND    lib_test_cpp)

    # Install
    install(TARGETS lib
            DESTINATION lib)
    install(FILES ${public_headers}
            DESTINATION include)
endif()
