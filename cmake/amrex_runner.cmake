# SPDX-License-Identifier: Apache-2.0
# Single-device application. Reuse the physical input and accepted-step clock.
find_package(MPI REQUIRED COMPONENTS C)
find_package(CUDAToolkit REQUIRED)
find_package(AMReX CONFIG REQUIRED)
if(NOT TARGET AMReX::amrex_3d OR NOT AMReX_CUDA_FOUND OR NOT CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
  message(FATAL_ERROR "Select AMReX 3D double precision with the CUDA backend and nvcc")
endif()
set_source_files_properties(${hundun_hierarchy} PROPERTIES LANGUAGE CUDA)
target_compile_definitions(hundun_amrex PRIVATE HUNDUN_AMREX=1 HUNDUN_AMREX_RUNNER=1
  MPICH_SKIP_MPICXX=1 OMPI_SKIP_MPICXX=1)
target_include_directories(hundun_amrex PRIVATE src include third_party/yyjson)
target_link_libraries(hundun_amrex PRIVATE AMReX::amrex_3d CUDA::cudart MPI::MPI_C)
set_target_properties(hundun_amrex PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
  CUDA_EXTENSIONS OFF CUDA_SEPARABLE_COMPILATION "${AMReX_GPU_RDC}")
target_compile_options(hundun_amrex PRIVATE
  "$<$<COMPILE_LANGUAGE:CUDA>:--fmad=false;--ftz=false;--prec-div=true;--prec-sqrt=true>")
if(MSVC)
  target_compile_definitions(hundun_amrex PRIVATE NOMINMAX _CRT_SECURE_NO_WARNINGS)
  target_compile_options(hundun_amrex PRIVATE
    "$<$<COMPILE_LANGUAGE:CXX>:/utf-8;/fp:strict;/Gy;/Gw;/bigobj;/Zc:__cplusplus;/Zc:preprocessor;/FImpi_compat_detail.hpp>")
  target_link_options(hundun_amrex PRIVATE /OPT:REF,ICF /INCREMENTAL:NO)
else()
  target_compile_options(hundun_amrex PRIVATE
    "$<$<COMPILE_LANGUAGE:CXX>:-ffp-contract=off;-fno-fast-math;-ffunction-sections;-fdata-sections>")
  target_link_options(hundun_amrex PRIVATE "LINKER:--gc-sections")
endif()
