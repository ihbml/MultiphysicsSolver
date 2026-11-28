cmake_minimum_required(VERSION 3.20)
project(cfd_solver_native LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(MSVC)
    add_compile_options(
        /std:c++20
        /O2
        /Oi
        /Ot
        /fp:precise
        /openmp
        /W4
        /MP
    )
    add_definitions(-D_CRT_SECURE_NO_WARNINGS -DNOMINMAX -DCFD_SOLVER_EXPORTS)
else()
    add_compile_options(-O3 -fno-fast-math -ffp-contract=off -fopenmp -Wall -Wextra)
    add_definitions(-DCFD_SOLVER_EXPORTS)
endif()

find_package(OpenMP REQUIRED)

add_library(cfd_solver_native SHARED
    src/cfd_solver_native.cpp
    src/fvm_scalar_mms.cpp
    src/simple_piso_solver.cpp
    src/coupled_solver.cpp
    src/jfnk_solver.cpp
)

target_link_libraries(cfd_solver_native PRIVATE OpenMP::OpenMP_CXX)

target_include_directories(cfd_solver_native PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

set_target_properties(cfd_solver_native PROPERTIES
    PREFIX ""
    OUTPUT_NAME "cfd_solver_native"
    RUNTIME_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/.."
    RUNTIME_OUTPUT_DIRECTORY_RELEASE "${CMAKE_CURRENT_SOURCE_DIR}/.."
    RUNTIME_OUTPUT_DIRECTORY_DEBUG "${CMAKE_CURRENT_SOURCE_DIR}/.."
    LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}/.."
    LIBRARY_OUTPUT_DIRECTORY_RELEASE "${CMAKE_CURRENT_SOURCE_DIR}/.."
    LIBRARY_OUTPUT_DIRECTORY_DEBUG "${CMAKE_CURRENT_SOURCE_DIR}/.."
)
