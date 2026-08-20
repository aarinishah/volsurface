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
    )
    target_link_libraries(volsurface_tests PRIVATE volsurface_core Catch2::Catch2WithMain)
    add_test(NAME volsurface_tests COMMAND volsurface_tests)
endif()
