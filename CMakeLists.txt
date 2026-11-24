cmake_minimum_required(VERSION 3.20)
project(volsurface CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

if(NOT CMAKE_BUILD_TYPE)
    set(CMAKE_BUILD_TYPE Release)
endif()

add_library(volsurface_core STATIC
    src/pricers/analytic.cpp
    src/pricers/monte_carlo.cpp
    src/market/chain.cpp
    src/models/heston.cpp
    src/pricers/gil_pelaez.cpp
    src/pricers/carr_madan.cpp
    src/calibration/objective.cpp
    src/calibration/calibrator.cpp
    src/pricers/binomial.cpp
    src/pricers/lsm.cpp
)
# NLopt: global (DIRECT-L) and local (L-BFGS) optimisers for calibration.
# Fetched at configure time so the project still builds from a clean clone;
# its optional language bindings and extras are switched off to keep that fast.
include(FetchContent)
# NLopt defaults BUILD_SHARED_LIBS to ON, which would silently turn our own library
# (and Catch2) into shared libraries too. Keep everything static so a clean-clone
# build has no runtime-library-path surprises.
set(BUILD_SHARED_LIBS OFF CACHE BOOL "" FORCE)
set(NLOPT_PYTHON OFF CACHE BOOL "" FORCE)
set(NLOPT_OCTAVE OFF CACHE BOOL "" FORCE)
set(NLOPT_MATLAB OFF CACHE BOOL "" FORCE)
set(NLOPT_GUILE OFF CACHE BOOL "" FORCE)
set(NLOPT_SWIG OFF CACHE BOOL "" FORCE)
set(NLOPT_TESTS OFF CACHE BOOL "" FORCE)
set(NLOPT_FORTRAN OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
    nlopt
    GIT_REPOSITORY https://github.com/stevengj/nlopt.git
    GIT_TAG v2.8.0
)
FetchContent_MakeAvailable(nlopt)

# Eigen (header-only linear algebra) for the Longstaff-Schwartz regression.
# SOURCE_SUBDIR points at a directory that does not exist so FetchContent only
# downloads the headers and skips Eigen's own CMake project (tests, docs, ...).
FetchContent_Declare(
    eigen
    GIT_REPOSITORY https://gitlab.com/libeigen/eigen.git
    GIT_TAG 3.4.0
    GIT_SHALLOW TRUE
    SOURCE_SUBDIR eigen-headers-only
)
FetchContent_MakeAvailable(eigen)
target_include_directories(volsurface_core SYSTEM PUBLIC ${eigen_SOURCE_DIR})

target_include_directories(volsurface_core PUBLIC include)
target_link_libraries(volsurface_core PUBLIC nlopt)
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
        tests/test_calibration.cpp
        tests/test_lsm.cpp
    )
    target_link_libraries(volsurface_tests PRIVATE volsurface_core Catch2::Catch2WithMain)
    # Lets test_chain.cpp find data/chains/ regardless of where the build
    # directory lives, without hardcoding an absolute path in source.
    target_compile_definitions(volsurface_tests PRIVATE VOLSURFACE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
    add_test(NAME volsurface_tests COMMAND volsurface_tests)
endif()

option(VOLSURFACE_BUILD_EXAMPLES "Build the example applications" ON)
if(VOLSURFACE_BUILD_EXAMPLES)
    add_executable(calibrate_heston examples/calibrate_heston.cpp)
    target_link_libraries(calibrate_heston PRIVATE volsurface_core)
    target_compile_definitions(calibrate_heston PRIVATE VOLSURFACE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")
endif()

option(VOLSURFACE_BUILD_BENCHMARKS "Build the benchmark executables" ON)
if(VOLSURFACE_BUILD_BENCHMARKS)
    add_executable(variance_reduction_benchmark
        benchmarks/variance_reduction.cpp
    )
    target_link_libraries(variance_reduction_benchmark PRIVATE volsurface_core)

    add_executable(lsm_table1 benchmarks/lsm_table1.cpp)
    target_link_libraries(lsm_table1 PRIVATE volsurface_core)
    target_compile_definitions(lsm_table1 PRIVATE VOLSURFACE_SOURCE_DIR="${CMAKE_SOURCE_DIR}")

    add_executable(convergence benchmarks/convergence.cpp)
    target_link_libraries(convergence PRIVATE volsurface_core)

    add_executable(heston_branch_cut
        benchmarks/heston_branch_cut.cpp
    )
    target_link_libraries(heston_branch_cut PRIVATE volsurface_core)
endif()
