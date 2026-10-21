cmake_minimum_required(VERSION 3.20)
project(volsurface CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_library(volsurface_core
    src/pricers/analytic.cpp
    src/pricers/monte_carlo.cpp
    src/market/chain.cpp
    src/models/heston.cpp
    src/pricers/gil_pelaez.cpp
    src/pricers/carr_madan.cpp
)
target_include_directories(volsurface_core PUBLIC include)
target_compile_options(volsurface_core PRIVATE -Wall -Wextra)

option(VOLSURFACE_BUILD_TESTS "Build the test suite" ON)
if(VOLSURFACE_BUILD_TESTS)
    include(FetchContent)
    FetchContent_Declare(
        Catch2
        GIT_REPOSITORY https://github.com/catchorg/Catch2.git
        GIT_TAG v3.7.1
    )
    FetchContent_MakeAvailable(Catch2)

    enable_testing()
    add_executable(volsurface_tests
        tests/test_analytic.cpp
        tests/test_monte_carlo.cpp
        tests/test_chain.cpp
        tests/test_heston.cpp
    )
    target_link_libraries(volsurface_tests PRIVATE volsurface_core Catch2::Catch2WithMain)
    # Lets test_chain.cpp find data/chains/ regardless of where the build
    # directory lives, without hardcoding an absolute path in source.
    target_compile_definitions(volsurface_tests PRIVATE VOLSURFACE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
    add_test(NAME volsurface_tests COMMAND volsurface_tests)
endif()

option(VOLSURFACE_BUILD_BENCHMARKS "Build the benchmark executables" ON)
if(VOLSURFACE_BUILD_BENCHMARKS)
    add_executable(variance_reduction_benchmark
        benchmarks/variance_reduction.cpp
    )
    target_link_libraries(variance_reduction_benchmark PRIVATE volsurface_core)

    add_executable(heston_branch_cut
        benchmarks/heston_branch_cut.cpp
    )
    target_link_libraries(heston_branch_cut PRIVATE volsurface_core)
endif()
