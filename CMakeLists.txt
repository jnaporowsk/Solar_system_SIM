cmake_minimum_required(VERSION 3.20)
project(nbody_simulation VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

#optimized build by default - the simulation runs many times faster than in Debug
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

#library with the whole logic - used by the program and (later) by the tests
add_library(nbody_core STATIC
    src/vector3d.cpp
    src/physics.cpp
    src/integrators.cpp
    src/simulation.cpp
    src/csv_io.cpp)
target_include_directories(nbody_core PUBLIC src)

if(MSVC)
    target_compile_options(nbody_core PUBLIC /W4 /permissive- /utf-8)
else()
    target_compile_options(nbody_core PUBLIC -Wall -Wextra -Wpedantic -Wshadow -Wfloat-conversion)
endif()

add_executable(nbody_sim src/main.cpp)
target_link_libraries(nbody_sim PRIVATE nbody_core)

enable_testing()
add_executable(nbody_tests tests/tests.cpp)
target_link_libraries(nbody_tests PRIVATE nbody_core)
add_test(NAME nbody_tests COMMAND nbody_tests)