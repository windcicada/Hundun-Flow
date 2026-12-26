# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

# Runtime Evidence V6 binds an exact executable digest to canonical build
# material.  This generated header contains no path or timestamp: those are
# locations/observations, not candidate identity.  The executable SHA-256 is
# computed over the mapped application ELF by the product at run start.
set(HUNDUN_SOURCE_COMMIT "unavailable")
set(HUNDUN_SOURCE_TREE "unavailable")
set(HUNDUN_SOURCE_CLEAN "false")
set(HUNDUN_SOURCE_DIRTY_SUMMARY "unavailable")
include("${hundun_repository_root}/cmake/HundunPerformanceSourceMetadata.cmake")
include("${hundun_repository_root}/cmake/HundunTargetIdentity.cmake")
find_package(Git QUIET)
set(HUNDUN_GIT_ROOT_MATCH FALSE)
if(Git_FOUND)
  execute_process(COMMAND "${GIT_EXECUTABLE}" rev-parse --show-toplevel
    WORKING_DIRECTORY "${hundun_repository_root}"
    RESULT_VARIABLE HUNDUN_GIT_ROOT_RESULT OUTPUT_VARIABLE HUNDUN_GIT_ROOT
    OUTPUT_STRIP_TRAILING_WHITESPACE ERROR_QUIET)
  if(HUNDUN_GIT_ROOT_RESULT EQUAL 0)
    file(REAL_PATH "${HUNDUN_GIT_ROOT}" HUNDUN_GIT_ROOT)
    file(REAL_PATH "${hundun_repository_root}" HUNDUN_EXPECTED_ROOT)
    if(HUNDUN_GIT_ROOT STREQUAL HUNDUN_EXPECTED_ROOT)
      set(HUNDUN_GIT_ROOT_MATCH TRUE)
    endif()
  endif()
endif()
hundun_identity_inputs("${hundun_repository_root}" HUNDUN_IDENTITY_INPUTS)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  ${HUNDUN_IDENTITY_INPUTS}
  "${hundun_repository_root}/${hundun_observer}")
if(HUNDUN_GIT_ROOT_MATCH)
  # Candidate identity is configure-time material, so an ordinary incremental
  # build must reconfigure when either the checked-out Git authority or any
  # product executable input changes.  In particular, linked worktrees keep HEAD
  # symbolic while the referenced branch file moves on commit.
  foreach(HUNDUN_GIT_AUTHORITY IN ITEMS HEAD index packed-refs)
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" rev-parse --git-path
              "${HUNDUN_GIT_AUTHORITY}"
      WORKING_DIRECTORY "${hundun_repository_root}"
      RESULT_VARIABLE HUNDUN_GIT_PATH_RESULT
      OUTPUT_VARIABLE HUNDUN_GIT_PATH
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET)
    if(HUNDUN_GIT_PATH_RESULT EQUAL 0 AND EXISTS "${HUNDUN_GIT_PATH}")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        "${HUNDUN_GIT_PATH}")
    endif()
  endforeach()
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" symbolic-ref -q HEAD
    WORKING_DIRECTORY "${hundun_repository_root}"
    RESULT_VARIABLE HUNDUN_GIT_SYMBOLIC_REF_RESULT
    OUTPUT_VARIABLE HUNDUN_GIT_SYMBOLIC_REF
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(HUNDUN_GIT_SYMBOLIC_REF_RESULT EQUAL 0)
    execute_process(
      COMMAND "${GIT_EXECUTABLE}" rev-parse --git-path
              "${HUNDUN_GIT_SYMBOLIC_REF}"
      WORKING_DIRECTORY "${hundun_repository_root}"
      RESULT_VARIABLE HUNDUN_GIT_REF_PATH_RESULT
      OUTPUT_VARIABLE HUNDUN_GIT_REF_PATH
      OUTPUT_STRIP_TRAILING_WHITESPACE
      ERROR_QUIET)
    if(HUNDUN_GIT_REF_PATH_RESULT EQUAL 0 AND EXISTS "${HUNDUN_GIT_REF_PATH}")
      set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
        "${HUNDUN_GIT_REF_PATH}")
    endif()
  endif()
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" rev-parse --verify HEAD
    WORKING_DIRECTORY "${hundun_repository_root}"
    RESULT_VARIABLE HUNDUN_GIT_COMMIT_RESULT
    OUTPUT_VARIABLE HUNDUN_GIT_COMMIT
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(HUNDUN_GIT_COMMIT_RESULT EQUAL 0 AND
     HUNDUN_GIT_COMMIT MATCHES "^[0-9a-fA-F]+$")
    string(TOLOWER "${HUNDUN_GIT_COMMIT}" HUNDUN_SOURCE_COMMIT)
  endif()
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" rev-parse --verify HEAD^{tree}
    WORKING_DIRECTORY "${hundun_repository_root}"
    RESULT_VARIABLE HUNDUN_GIT_TREE_RESULT
    OUTPUT_VARIABLE HUNDUN_GIT_TREE
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  if(HUNDUN_GIT_TREE_RESULT EQUAL 0 AND
     HUNDUN_GIT_TREE MATCHES "^[0-9a-fA-F]+$")
    string(TOLOWER "${HUNDUN_GIT_TREE}" HUNDUN_SOURCE_TREE)
  endif()
  execute_process(
    COMMAND "${GIT_EXECUTABLE}" status --porcelain=v1 --untracked-files=normal
            -- CMakeLists.txt cmake VERSION
            include src third_party/yyjson
    WORKING_DIRECTORY "${hundun_repository_root}"
    RESULT_VARIABLE HUNDUN_GIT_STATUS_RESULT
    OUTPUT_VARIABLE HUNDUN_GIT_STATUS
    OUTPUT_STRIP_TRAILING_WHITESPACE
    ERROR_QUIET)
  hundun_source_status_metadata(
    "${HUNDUN_GIT_STATUS_RESULT}" "${HUNDUN_GIT_STATUS}"
    HUNDUN_SOURCE_CLEAN HUNDUN_SOURCE_DIRTY_SUMMARY)
endif()

if(NOT HUNDUN_GIT_ROOT_MATCH)
  hundun_archive_source_metadata("${hundun_repository_root}"
    HUNDUN_SOURCE_COMMIT HUNDUN_SOURCE_TREE HUNDUN_ARCHIVE_IDENTITY_AVAILABLE)
  if(NOT HUNDUN_ARCHIVE_IDENTITY_AVAILABLE)
    message(FATAL_ERROR "source identity requires the project Git checkout or expanded .git_archival.txt")
  endif()
  set(HUNDUN_SOURCE_DIRTY_SUMMARY "exported-source-content-recorded")
  set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
    "${hundun_repository_root}/.git_archival.txt")
endif()

string(TOUPPER "${CMAKE_BUILD_TYPE}" HUNDUN_BUILD_TYPE_UPPER)
set(HUNDUN_C_FLAGS "${CMAKE_C_FLAGS} ${CMAKE_C_FLAGS_${HUNDUN_BUILD_TYPE_UPPER}}")
string(STRIP "${HUNDUN_C_FLAGS}" HUNDUN_C_FLAGS)
set(HUNDUN_CORE_IDENTITY_INPUTS ${HUNDUN_IDENTITY_INPUTS})
list(REMOVE_ITEM HUNDUN_CORE_IDENTITY_INPUTS "${hundun_repository_root}/${hundun_entry}")
hundun_source_content_digest("${hundun_repository_root}" HUNDUN_CORE_CONTENT
  ${HUNDUN_CORE_IDENTITY_INPUTS})
set(HUNDUN_PERFORMANCE_COMPILER_FLAGS
  "${CMAKE_CXX_FLAGS} ${CMAKE_CXX_FLAGS_${HUNDUN_BUILD_TYPE_UPPER}}")
string(STRIP "${HUNDUN_PERFORMANCE_COMPILER_FLAGS}"
  HUNDUN_PERFORMANCE_COMPILER_FLAGS)
set(HUNDUN_PERFORMANCE_LINK_FLAGS
  "${CMAKE_EXE_LINKER_FLAGS} ${CMAKE_EXE_LINKER_FLAGS_${HUNDUN_BUILD_TYPE_UPPER}}")
string(STRIP "${HUNDUN_PERFORMANCE_LINK_FLAGS}"
  HUNDUN_PERFORMANCE_LINK_FLAGS)
string(SHA256 HUNDUN_SOURCE_HEAD_SHA256
  "hundun-git-head-v1:${HUNDUN_SOURCE_COMMIT}")
string(SHA256 HUNDUN_SOURCE_TREE_SHA256
  "hundun-git-tree-v1:${HUNDUN_SOURCE_TREE}")
set(HUNDUN_BUILD_MANIFEST_CANONICAL
  "schema=HUNDUN_BUILD_MANIFEST_V2\n")
string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL
  "head=${HUNDUN_SOURCE_HEAD_SHA256}\n"
  "tree=${HUNDUN_SOURCE_TREE_SHA256}\n"
  "core_source_clean=${HUNDUN_SOURCE_CLEAN}\n"
  "core_dirty_summary=${HUNDUN_SOURCE_DIRTY_SUMMARY}\n"
  "core_source_content_sha256=${HUNDUN_CORE_CONTENT}\n"
  "c_compiler_id=${CMAKE_C_COMPILER_ID}\n"
  "c_compiler_version=${CMAKE_C_COMPILER_VERSION}\n"
  "c_compiler_flags=${HUNDUN_C_FLAGS}\n"
  "c_standard_default=${CMAKE_C_STANDARD_COMPUTED_DEFAULT}\n"
  "cxx_standard=17\n"
  "core_definitions=OMPI_SKIP_MPICXX=1,MPICH_SKIP_MPICXX=1\n"
  "mpi_c_compile_options=${MPI_C_COMPILE_OPTIONS}\n"
  "mpi_c_link_flags=${MPI_C_LINK_FLAGS}\n"
  "compiler_id=${CMAKE_CXX_COMPILER_ID}\n"
  "compiler_version=${CMAKE_CXX_COMPILER_VERSION}\n"
  "compiler_flags=${HUNDUN_PERFORMANCE_COMPILER_FLAGS}\n"
  "link_flags=${HUNDUN_PERFORMANCE_LINK_FLAGS}\n"
  "build_type=${CMAKE_BUILD_TYPE}\n"
  "product_version=${HUNDUN_PRODUCT_VERSION}\n"
  "tests=${HUNDUN_BUILD_TESTS}\n"
  "asan=${HUNDUN_ENABLE_ASAN}\n"
  "ubsan=${HUNDUN_ENABLE_UBSAN}\n"
  "hypre=${HUNDUN_ENABLE_HYPRE}\n")
if(HUNDUN_ENABLE_CUDA)
  get_target_property(device_options hundun_cuda COMPILE_OPTIONS)
  string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL
    "cuda_compiler=${CMAKE_CUDA_COMPILER_ID} ${CMAKE_CUDA_COMPILER_VERSION}\n"
    "cuda_architectures=${CMAKE_CUDA_ARCHITECTURES}\n"
    "cuda_options=${device_options}\n"
    "cuda_flags=${CMAKE_CUDA_FLAGS} ${CMAKE_CUDA_FLAGS_${HUNDUN_BUILD_TYPE_UPPER}}\n")
  file(SHA256 "${HUNDUN_COAST_IJ_LIBRARY}" cuda_ij_digest)
  string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL "cuda_coast_ij_sha256=${cuda_ij_digest}\n")
endif()
if(HUNDUN_DVODE_LIBRARY)
  foreach(component IN ITEMS DVODE GFORTRAN)
    set(library "${HUNDUN_${component}_LIBRARY}")
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${library}")
    file(SHA256 "${library}" digest)
    string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL "${component}_sha256=${digest}\n")
  endforeach()
  string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL "coast_options=${hundun_coast_options}\n")
endif()
if(HUNDUN_ENABLE_REACTING_CANTERA)
  file(SHA256 "${HUNDUN_CANTERA_PACKAGE_ROOT}/lib/libcantera_shared.so.3.2.0" HUNDUN_REACTING_CANTERA_SHA256)
  string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL
    "reacting_cantera=ON\ncantera_shared_sha256=${HUNDUN_REACTING_CANTERA_SHA256}\n")
endif()
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
hundun_target_manifest(core none HUNDUN_BUILD_MANIFEST_SHA256)
file(SHA256 "${CMAKE_CURRENT_SOURCE_DIR}/${hundun_entry}" HUNDUN_APP_ENTRY)
hundun_target_manifest(hundun "${HUNDUN_APP_ENTRY}" HUNDUN_APP_MANIFEST "${hundun_entry}")
file(SHA256 "${hundun_repository_root}/${hundun_observer}" HUNDUN_RUNNER_ENTRY)
hundun_target_manifest(thin_domain_runner "${HUNDUN_RUNNER_ENTRY}" HUNDUN_RUNNER_MANIFEST "${hundun_observer}")
foreach(HUNDUN_METADATA_FIELD IN ITEMS
    HUNDUN_SOURCE_COMMIT
    HUNDUN_SOURCE_TREE
    HUNDUN_SOURCE_HEAD_SHA256
    HUNDUN_SOURCE_TREE_SHA256
    HUNDUN_SOURCE_DIRTY_SUMMARY
    HUNDUN_PERFORMANCE_COMPILER_FLAGS
    HUNDUN_PERFORMANCE_LINK_FLAGS
    HUNDUN_BUILD_MANIFEST_SHA256)
  hundun_escape_cpp_string(
    "${${HUNDUN_METADATA_FIELD}}" HUNDUN_METADATA_ESCAPED)
  set("${HUNDUN_METADATA_FIELD}_ESCAPED" "${HUNDUN_METADATA_ESCAPED}")
endforeach()
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/app_identity_build.hpp.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/app_identity_build.hpp"
  @ONLY)
