cmake_minimum_required(VERSION 3.20)

project(algebra_cpp23 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)

# Boost.Multiprecision in standalone mode needs only Boost.Config (both header-only).
FetchContent_Declare(boost_config
    GIT_REPOSITORY https://github.com/boostorg/config.git
    GIT_TAG boost-1.90.0
    GIT_SHALLOW TRUE)
FetchContent_Declare(boost_multiprecision
    GIT_REPOSITORY https://github.com/boostorg/multiprecision.git
    GIT_TAG boost-1.90.0
    GIT_SHALLOW TRUE)
FetchContent_Declare(doctest
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG v2.4.12
    GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(boost_config boost_multiprecision doctest)

# Header-only library target
add_library(algebra INTERFACE)
target_include_directories(algebra INTERFACE ${CMAKE_CURRENT_SOURCE_DIR}/include)
target_link_libraries(algebra INTERFACE Boost::multiprecision Boost::config)

if(MSVC AND NOT CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    set(ALGEBRA_WARNINGS /W4)
else()
    set(ALGEBRA_WARNINGS -Wall -Wextra -Wpedantic)
endif()

function(algebra_executable name)
    add_executable(${name} ${ARGN})
    target_link_libraries(${name} PRIVATE algebra)
    target_compile_options(${name} PRIVATE ${ALGEBRA_WARNINGS})
endfunction()

algebra_executable(demo examples/demo.cpp)

algebra_executable(tests
    tests/main.cpp
    tests/test_groups.cpp
    tests/test_rings.cpp
    tests/test_integer.cpp
    tests/test_univariate.cpp
    tests/test_monomials.cpp
    tests/test_multivariate.cpp
    tests/test_parser.cpp
    tests/test_s_polynomial.cpp
    tests/test_groebner.cpp
    tests/test_concepts.cpp)
target_link_libraries(tests PRIVATE doctest::doctest)
if(CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
    # doctest registers test cases with __COUNTER__, which clang 22 reports as a C2y extension
    target_compile_options(tests PRIVATE -Wno-c2y-extensions)
endif()

algebra_executable(bench_poly bench/bench_poly.cpp)
algebra_executable(bench_groebner bench/bench_groebner.cpp)

enable_testing()
add_test(NAME tests COMMAND tests)
