cmake_minimum_required(VERSION 3.20)
project(cfd_solver_native LANGUAGES CXX)

option(CFD_ENABLE_CUDA "Enable optional CUDA 4-quadrant FVM backend" OFF)
option(CFD_ENABLE_MPI "Enable optional MPI-4.0/3.1 distributed HPC backend" OFF)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(MSVC)
    add_compile_options(
        $<$<COMPILE_LANGUAGE:CXX>:/std:c++20>
        $<$<COMPILE_LANGUAGE:CXX>:/O2>
        $<$<COMPILE_LANGUAGE:CXX>:/Oi>
        $<$<COMPILE_LANGUAGE:CXX>:/Ot>
        $<$<COMPILE_LANGUAGE:CXX>:/arch:AVX2>
        $<$<COMPILE_LANGUAGE:CXX>:/fp:precise>
        $<$<COMPILE_LANGUAGE:CXX>:/openmp>
        $<$<COMPILE_LANGUAGE:CXX>:/W4>
        $<$<COMPILE_LANGUAGE:CXX>:/MP>
    )
    add_definitions(-D_CRT_SECURE_NO_WARNINGS -DNOMINMAX -DCFD_SOLVER_EXPORTS)
else()
    add_compile_options(
        $<$<COMPILE_LANGUAGE:CXX>:-O3>
        $<$<COMPILE_LANGUAGE:CXX>:-fno-fast-math>
        $<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off>
        $<$<COMPILE_LANGUAGE:CXX>:-fopenmp>
        $<$<COMPILE_LANGUAGE:CXX>:-Wall>
        $<$<COMPILE_LANGUAGE:CXX>:-Wextra>
    )
    add_definitions(-DCFD_SOLVER_EXPORTS)
endif()

find_package(OpenMP REQUIRED)

set(SOLVER_SOURCES
    src/cfd_solver_native.cpp
    src/fvm_scalar_mms.cpp
    src/simple_piso_solver.cpp
    src/coupled_solver.cpp
    src/jfnk_solver.cpp
    src/insitu_postproc.cpp
    src/flow_solver_ex.cpp
    src/compressible_solver.cpp
    src/harmonic_balance.cpp
    src/radiation_cht_solver.cpp
    src/acoustics_solver.cpp
    src/chemistry_solver.cpp
    src/multiphase_vof_solver.cpp
    src/solid_fsi_solver.cpp
    src/cluster_c_solver.cpp
    src/opt_adjoint_solver.cpp
    src/phase5a_em_electrochem_solver.cpp
    src/phase5c_mfg_visco_dem_solver.cpp
    src/phase5d_special_physics_solver.cpp
    src/mpi_hpc_layer.cpp
    src/ml_bridge_solver.cpp
    src/phase5i_advanced_kernels.cpp
)

if(CFD_ENABLE_CUDA)
    enable_language(CUDA)
    find_package(CUDAToolkit REQUIRED)
    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        if(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "13.0")
            set(CMAKE_CUDA_ARCHITECTURES "61;75;80;89")
        else()
            set(CMAKE_CUDA_ARCHITECTURES "75;80;89;90")
        endif()
    endif()
    set(CMAKE_CUDA_STANDARD 17)
    set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    list(APPEND SOLVER_SOURCES cuda/fvm_cuda_kernels.cu cuda/fvm_gpu_precond.cu cuda/fvm_radiation_cuda.cu cuda/fvm_phase5a_cuda.cu cuda/fvm_phase5c_cuda.cu cuda/fvm_phase5d_cuda.cu cuda/fvm_gpu_ipc_cuda.cu)
endif()

if(CFD_ENABLE_MPI)
    find_package(MPI REQUIRED COMPONENTS CXX)
endif()

add_library(cfd_solver_native SHARED ${SOLVER_SOURCES})

target_link_libraries(cfd_solver_native PRIVATE OpenMP::OpenMP_CXX)

if(CFD_ENABLE_MPI)
    target_compile_definitions(cfd_solver_native PRIVATE CFD_ENABLE_MPI=1)
    target_link_libraries(cfd_solver_native PRIVATE MPI::MPI_CXX)
endif()

if(CFD_ENABLE_CUDA)
    target_compile_definitions(cfd_solver_native PRIVATE CFD_ENABLE_CUDA=1)
    if(TARGET CUDA::cudart_static)
        target_link_libraries(cfd_solver_native PRIVATE CUDA::cudart_static)
    else()
        target_link_libraries(cfd_solver_native PRIVATE CUDA::cudart)
    endif()
    if(MSVC)
        target_compile_options(cfd_solver_native PRIVATE
            $<$<COMPILE_LANGUAGE:CUDA>:-allow-unsupported-compiler>
            $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=/openmp>
        )
        if(CMAKE_CUDA_COMPILER_VERSION VERSION_LESS "13.0")
            target_compile_options(cfd_solver_native PRIVATE
                $<$<COMPILE_LANGUAGE:CUDA>:-Wno-deprecated-gpu-targets>
            )
        endif()
    endif()
endif()

target_include_directories(cfd_solver_native PUBLIC
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
    $<INSTALL_INTERFACE:include>
)

# Optional Phase 5H ONNX Runtime C-API header detection (dynamic runtime LoadLibrary/dlopen;
# zero link-time dependency on onnxruntime.lib).
set(_CFD_ORT_INCLUDE_DIR "")
if(DEFINED ENV{ONNXRUNTIME_ROOT} AND EXISTS "$ENV{ONNXRUNTIME_ROOT}/include/onnxruntime_c_api.h")
    set(_CFD_ORT_INCLUDE_DIR "$ENV{ONNXRUNTIME_ROOT}/include")
elseif(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../../../.cache/onnxruntime/include/onnxruntime_c_api.h")
    set(_CFD_ORT_INCLUDE_DIR "${CMAKE_CURRENT_SOURCE_DIR}/../../../.cache/onnxruntime/include")
endif()
if(_CFD_ORT_INCLUDE_DIR)
    message(STATUS "CFDSolver Phase 5H: ONNX Runtime C-API header found at ${_CFD_ORT_INCLUDE_DIR}")
    target_include_directories(cfd_solver_native PRIVATE "${_CFD_ORT_INCLUDE_DIR}")
    target_compile_definitions(cfd_solver_native PRIVATE CFD_HAS_ORT_HEADER=1)
else()
    message(STATUS "CFDSolver Phase 5H: ONNX Runtime C-API header not found (stub mode; run tools/fetch_onnxruntime.py)")
endif()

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
