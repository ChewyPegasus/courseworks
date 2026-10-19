cmake_minimum_required(VERSION 3.16)

project(euclidean_rings_cpp20 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)
include(CTest)

FetchContent_Declare(
    doctest
    GIT_REPOSITORY https://github.com/doctest/doctest.git
    GIT_TAG v2.4.12
)

FetchContent_MakeAvailable(doctest)

if(MSVC)
    add_compile_options(/W4)
else()
    add_compile_options(-Wall -Wextra -Wpedantic)
endif()

add_executable(main
    src/main.cpp
)

add_executable(demo
    examples/demo.cpp
)

add_executable(basic_tests
    tests/basic_tests.cpp
)

target_include_directories(main PRIVATE ${CMAKE_SOURCE_DIR}/include)
target_include_directories(demo PRIVATE ${CMAKE_SOURCE_DIR}/include)
target_include_directories(basic_tests PRIVATE
    ${CMAKE_SOURCE_DIR}/include
    ${CMAKE_SOURCE_DIR}/tests
)

target_link_libraries(basic_tests PRIVATE doctest::doctest)

if(MINGW)
    get_filename_component(MINGW_BIN_DIR "${CMAKE_CXX_COMPILER}" DIRECTORY)

    foreach(target main demo basic_tests)
        add_custom_command(TARGET ${target} POST_BUILD
            COMMAND ${CMAKE_COMMAND} -E copy_if_different
                "${MINGW_BIN_DIR}/libstdc++-6.dll"
                "${MINGW_BIN_DIR}/libgcc_s_seh-1.dll"
                "${MINGW_BIN_DIR}/libwinpthread-1.dll"
                $<TARGET_FILE_DIR:${target}>
        )
    endforeach()
endif()

enable_testing()
add_test(NAME basic_tests COMMAND basic_tests)

if(MINGW)
    string(REPLACE "\\" "/" HOST_PATH "$ENV{PATH}")
    set_tests_properties(basic_tests PROPERTIES
        ENVIRONMENT "PATH=$<TARGET_FILE_DIR:basic_tests>;${HOST_PATH}"
    )
endif()