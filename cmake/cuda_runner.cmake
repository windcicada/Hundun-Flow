# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.12


# The small executable shares the physical driver and archive formats.
# Its only numerical backend on the time loop is the resident CUDA path.
find_package(MPI REQUIRED COMPONENTS C)
find_package(CUDAToolkit REQUIRED)
if(NOT EXISTS "${HUNDUN_GFORTRAN_LIBRARY}" OR IS_DIRECTORY "${HUNDUN_GFORTRAN_LIBRARY}")
  message(FATAL_ERROR "Provide HUNDUN_GFORTRAN_LIBRARY for the original archive random stream")
endif()

target_include_directories(hundun_gpu PRIVATE src include third_party/yyjson)
target_compile_definitions(hundun_gpu PRIVATE
  HUNDUN_COAST_RUNTIME=1 HUNDUN_CUDA=1 HUNDUN_CUDA_RUNNER=1
  HUNDUN_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}"
  MPICH_SKIP_MPICXX=1 OMPI_SKIP_MPICXX=1)
target_link_libraries(hundun_gpu PRIVATE
  hundun_cuda CUDA::cudart MPI::MPI_C "${HUNDUN_GFORTRAN_LIBRARY}")
if(MSVC)
  target_compile_definitions(hundun_gpu PRIVATE NOMINMAX _CRT_SECURE_NO_WARNINGS)
  target_compile_options(hundun_gpu PRIVATE /utf-8 /fp:strict /Gy /Gw
    "$<$<COMPILE_LANGUAGE:CXX>:/Zc:__cplusplus;/Zc:preprocessor;/FImpi_compat_detail.hpp>")
  target_link_options(hundun_gpu PRIVATE /OPT:REF,ICF /INCREMENTAL:NO)
else()
  target_compile_options(hundun_gpu PRIVATE -fno-fast-math -ffp-contract=off)
endif()
