# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

cmake_minimum_required(VERSION 3.21)

file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/../../VERSION" HUNDUN_PRODUCT_VERSION LIMIT_COUNT 1)
if(NOT HUNDUN_PRODUCT_VERSION MATCHES "^[0-9]+\\.[0-9]+\\.[0-9]+$")
  message(FATAL_ERROR "VERSION must contain a semantic product version")
endif()
project(HundunFlow VERSION ${HUNDUN_PRODUCT_VERSION} LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(HUNDUN_BUILD_TESTS "Build HUNDUN-FLOW tests" OFF)
option(HUNDUN_ENABLE_ASAN "Enable AddressSanitizer" OFF)
option(HUNDUN_ENABLE_UBSAN "Enable UndefinedBehaviorSanitizer" OFF)
option(HUNDUN_ENABLE_HYPRE "Enable the isolated HYPRE Struct adapter" OFF)
option(HUNDUN_BUILD_PORTABLE_CANTERA "Build the isolated Stage 4 donor backend (no product admission)" OFF)
option(HUNDUN_ENABLE_REACTING_CANTERA "Connect the verified Cantera backend to product reacting cases" OFF)
set(HUNDUN_CANTERA_PACKAGE_ROOT "" CACHE PATH "Root of the verified Cantera 3.2.0 package")
set(HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM "" CACHE FILEPATH "Synthetic backend conformance mechanism")

find_package(MPI 3 REQUIRED COMPONENTS C)
find_package(Threads REQUIRED)

if(HUNDUN_ENABLE_HYPRE)
  find_package(HYPRE REQUIRED)
endif()

get_filename_component(hundun_repository_root
  "${CMAKE_CURRENT_SOURCE_DIR}/../.." ABSOLUTE)
if(HUNDUN_BUILD_PORTABLE_CANTERA OR HUNDUN_ENABLE_REACTING_CANTERA)
  include("${hundun_repository_root}/cmake/HundunPortableCantera.cmake")
  hundun_configure_cantera_package("${HUNDUN_CANTERA_PACKAGE_ROOT}")
  # The portable option retains the standalone backend. Product linkage is
  # explicit through HUNDUN_ENABLE_REACTING_CANTERA; case admission is separate.
  add_library(hundun_v04_portable_cantera STATIC EXCLUDE_FROM_ALL
    src/models_cantera.cpp src/models_combustion.cpp src/models_chemistry_adapter.cpp
    src/models_spray_properties.cpp src/models_esf.cpp)
  target_include_directories(hundun_v04_portable_cantera PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
  target_link_libraries(hundun_v04_portable_cantera PRIVATE
    hundun_third_party_cantera)
endif()
set(hundun_v04_yyjson_root "${hundun_repository_root}/third_party/yyjson")
foreach(hundun_v04_yyjson_file IN ITEMS yyjson.c yyjson.h UPSTREAM.json)
  if(NOT EXISTS "${hundun_v04_yyjson_root}/${hundun_v04_yyjson_file}")
    message(FATAL_ERROR
      "v0.4 requires bundled yyjson at the fixed repository path: "
      "${hundun_v04_yyjson_root}/${hundun_v04_yyjson_file}")
  endif()
endforeach()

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
hundun_v04_identity_inputs("${hundun_repository_root}" HUNDUN_V04_IDENTITY_INPUTS)
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS
  ${HUNDUN_V04_IDENTITY_INPUTS}
  "${hundun_repository_root}/tools/v04_thin_domain_runner.cpp")
if(HUNDUN_GIT_ROOT_MATCH)
  # Candidate identity is configure-time material, so an ordinary incremental
  # build must reconfigure when either the checked-out Git authority or any
  # v0.4 executable input changes.  In particular, linked worktrees keep HEAD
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
            -- CMakeLists.txt cmake versions/v0.4/CMakeLists.txt
            versions/v0.4/include versions/v0.4/src third_party/yyjson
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
set(HUNDUN_CORE_IDENTITY_INPUTS ${HUNDUN_V04_IDENTITY_INPUTS})
list(FILTER HUNDUN_CORE_IDENTITY_INPUTS EXCLUDE REGEX "/src/app_main.cpp$")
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
  "schema=HUNDUN_V04_BUILD_MANIFEST_V2\n")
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
  "source_version=v0.4\n"
  "product_version=${HUNDUN_PRODUCT_VERSION}\n"
  "tests=${HUNDUN_BUILD_TESTS}\n"
  "asan=${HUNDUN_ENABLE_ASAN}\n"
  "ubsan=${HUNDUN_ENABLE_UBSAN}\n"
  "hypre=${HUNDUN_ENABLE_HYPRE}\n")
if(HUNDUN_ENABLE_REACTING_CANTERA)
  file(SHA256 "${HUNDUN_CANTERA_PACKAGE_ROOT}/lib/libcantera_shared.so.3.2.0" HUNDUN_REACTING_CANTERA_SHA256)
  string(APPEND HUNDUN_BUILD_MANIFEST_CANONICAL
    "reacting_cantera=ON\ncantera_shared_sha256=${HUNDUN_REACTING_CANTERA_SHA256}\n")
endif()
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
hundun_target_manifest(core none HUNDUN_BUILD_MANIFEST_SHA256)
file(SHA256 "${CMAKE_CURRENT_SOURCE_DIR}/src/app_main.cpp" HUNDUN_APP_ENTRY)
hundun_target_manifest(hundun "${HUNDUN_APP_ENTRY}" HUNDUN_APP_MANIFEST versions/v0.4/src/app_main.cpp)
file(SHA256 "${hundun_repository_root}/tools/v04_thin_domain_runner.cpp" HUNDUN_RUNNER_ENTRY)
hundun_target_manifest(v04_thin_domain_runner "${HUNDUN_RUNNER_ENTRY}" HUNDUN_RUNNER_MANIFEST tools/v04_thin_domain_runner.cpp)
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
file(MAKE_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}/generated")
configure_file(
  "${CMAKE_CURRENT_SOURCE_DIR}/src/app_identity_build.hpp.in"
  "${CMAKE_CURRENT_BINARY_DIR}/generated/app_identity_build.hpp"
  @ONLY)

add_library(hundun_v04_build_options INTERFACE)
target_compile_definitions(hundun_v04_build_options INTERFACE
  OMPI_SKIP_MPICXX=1
  MPICH_SKIP_MPICXX=1)
if(HUNDUN_ENABLE_ASAN OR HUNDUN_ENABLE_UBSAN)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    message(FATAL_ERROR
      "v0.4 sanitizers require a GNU or Clang C++ compiler; found "
      "${CMAKE_CXX_COMPILER_ID}")
  endif()

  set(hundun_v04_sanitizer_flags "")
  if(HUNDUN_ENABLE_ASAN)
    list(APPEND hundun_v04_sanitizer_flags -fsanitize=address)
  endif()
  if(HUNDUN_ENABLE_UBSAN)
    list(APPEND hundun_v04_sanitizer_flags -fsanitize=undefined)
  endif()
  target_compile_options(hundun_v04_build_options INTERFACE
    ${hundun_v04_sanitizer_flags})
  target_link_options(hundun_v04_build_options INTERFACE
    ${hundun_v04_sanitizer_flags})
endif()

set(hundun_v04_core_sources
  src/common_terminal_audit.c
  src/app_case.cpp
  src/app_driver.cpp
  src/app_coast.cpp
  src/app_run.cpp
  src/app_import.cpp
  src/app_failure_report.cpp
  src/app_evidence_detail.cpp
  src/app_identity.cpp
  src/app_mpi_runtime.cpp
  src/bc_apply.cpp
  src/bc_compile.cpp
  src/bc_nscbc.cpp
  src/bc_thermo.cpp
  src/bc_time.cpp
  src/core_arena.cpp
  src/core_execution_graph.cpp
  src/core_field_registry.cpp
  src/core_product_freeze.cpp
  src/core_spray_advance.cpp
  src/core_spray.cpp
  src/core_resource_contract.cpp
  src/core_revision.cpp
  src/core_status.cpp
  src/core_step.cpp
  src/core_transaction.cpp
  src/mesh_cartesian.cpp
  src/mesh_decomposition.cpp
  src/mesh_focus.cpp
  src/mesh_ibm_import.cpp
  src/mesh_ibm_plan.cpp
  src/mesh_ibm_reconstruction.cpp
  src/mesh_ibm_surface.cpp
  src/mesh_ibm_topology.cpp
  src/mesh_stl_scan.cpp
  src/models_combustion.cpp
  src/models_esf.cpp
  src/models_tcr.cpp
  src/models_tcr_dynamic.cpp
  src/models_tcr_dyn711.cpp
  src/core_tcr_dynamic.cpp
  src/models_chemistry_adapter.cpp
  src/models_exchange_batch.cpp
  src/models_exchange_routing.cpp
  src/models_exchange_owner.cpp
  src/models_portable_composition.cpp
  src/models_spray.cpp
  src/models_spray_breakup.cpp
  src/models_spray_sgs.cpp
  src/models_spray_sgs_step.cpp
  src/models_spray_remap.cpp
  src/models_spray_mechanics.cpp
  src/models_spray_migration.cpp
  src/models_spray_parcel.cpp
  src/models_spray_source.cpp
  src/models_spray_transaction.cpp
  src/models_spray_transfer.cpp
  src/models_spray_properties.cpp
  src/models_spray_film_bridge.cpp
  src/models_spray_events.cpp
  src/parallel_cpu.cpp
  src/parallel_halo.cpp
  src/parallel_ibm_donor.cpp
  src/physics_contribution.cpp
  src/physics_derived.cpp
  src/physics_input.cpp
  src/physics_thermo.cpp
  src/physics_transport.cpp
  src/physics_vreman.cpp
  src/physics_wale.cpp
  src/physics_smag.cpp
  src/physics_sgs.cpp
  src/physics_wall_function.cpp
  src/io_service_plan.cpp
  src/io_restart.cpp
  src/io_visit.cpp
  src/io_legacy.cpp
  src/io_screen.cpp
  src/io_monitor.cpp
  src/io_evidence.cpp
  src/solver_cartesian.cpp
  src/solver_candidate_boundary.cpp
  src/solver_diffusion.cpp
  src/solver_enthalpy.cpp
  src/solver_equations.cpp
  src/solver_face_flux.cpp
  src/solver_hypre.cpp
  src/solver_ibm_force.cpp
  src/solver_ibm_equations.cpp
  src/solver_ibm_pressure.cpp
  src/solver_initialization_projection.cpp
  src/solver_krylov.cpp
  src/solver_linear_state.cpp
  src/solver_mg.cpp
  src/solver_mg_workspace.cpp
  src/solver_momentum.cpp
  src/solver_piso.cpp
  src/solver_pressure.cpp
  src/solver_pressure_energy.cpp
  src/solver_reduction.cpp
  src/solver_species.cpp
  src/solver_thermophysical_predictor.cpp
  src/solver_thermophysical_rates.cpp
  "${hundun_v04_yyjson_root}/yyjson.c")

set(HUNDUN_DVODE_LIBRARY "" CACHE FILEPATH "DVODE object or library with its linear algebra dependencies")
set(HUNDUN_GFORTRAN_LIBRARY "" CACHE FILEPATH "GNU Fortran runtime for DVODE and random state")
if(HUNDUN_DVODE_LIBRARY)
  if(NOT HUNDUN_GFORTRAN_LIBRARY)
    message(FATAL_ERROR "COAST JL4 requires HUNDUN_GFORTRAN_LIBRARY")
  endif()
  set_source_files_properties(src/app_coast.cpp PROPERTIES
    COMPILE_DEFINITIONS HUNDUN_COAST_RUNTIME=1
    COMPILE_OPTIONS "-ffp-contract=off;-fno-fast-math")
endif()

function(hundun_v04_configure_core target_name)
  if(HUNDUN_DVODE_LIBRARY)
    target_link_libraries(${target_name} PRIVATE "${HUNDUN_DVODE_LIBRARY}" "${HUNDUN_GFORTRAN_LIBRARY}" m)
  endif()
  target_include_directories(${target_name} PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
  target_include_directories(${target_name} PRIVATE
    "${hundun_v04_yyjson_root}"
    "${CMAKE_CURRENT_BINARY_DIR}/generated")
  target_link_libraries(${target_name} PUBLIC
    hundun_v04_build_options
    MPI::MPI_C)
  target_link_libraries(${target_name} PRIVATE
    Threads::Threads)
  if(HUNDUN_ENABLE_REACTING_CANTERA)
    target_compile_definitions(${target_name} PRIVATE HUNDUN_V04_REACTING_CANTERA=1)
    target_link_libraries(${target_name} PRIVATE hundun_v04_portable_cantera)
  endif()
  if(HUNDUN_ENABLE_HYPRE)
    target_compile_definitions(${target_name} PRIVATE
      HUNDUN_V04_HAVE_HYPRE=1)
    target_link_libraries(${target_name} PRIVATE HYPRE::HYPRE)
  endif()
endfunction()

# The production core is independent of whether tests are configured.
add_library(hundun_v04_core STATIC ${hundun_v04_core_sources})
hundun_v04_configure_core(hundun_v04_core)

add_executable(hundun
  src/app_main.cpp)
target_link_libraries(hundun PRIVATE hundun_v04_core)
target_include_directories(hundun PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_compile_definitions(hundun PRIVATE
  HUNDUN_RUNTIME_TARGET_MANIFEST="${HUNDUN_APP_MANIFEST}"
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}")

# Benchmark observer for segmented Re=3900 thin-domain runs.  It links the
# production core and has no test-access hooks, so adding the observer cannot
# change the numerical product executable or its compile definitions.
add_executable(v04_thin_domain_runner
  "${hundun_repository_root}/tools/v04_thin_domain_runner.cpp")
target_link_libraries(v04_thin_domain_runner PRIVATE hundun_v04_core)
target_compile_definitions(v04_thin_domain_runner PRIVATE
  HUNDUN_RUNTIME_TARGET_MANIFEST="${HUNDUN_RUNNER_MANIFEST}")
target_include_directories(v04_thin_domain_runner PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/src")

# Offline, audited GTMC mean-field transfer bridge.  It deliberately writes a
# legacy V1 restart so the first solver step performs backward-Euler history
# recovery instead of treating synthesized history as an exact checkpoint.
add_executable(v04_mesh_restart_import
  "${hundun_repository_root}/tools/v04_mesh_restart_import.cpp")
target_link_libraries(v04_mesh_restart_import PRIVATE hundun_v04_core)

# Full stochastic current-state migration with explicit method recovery.
add_executable(v04_pdf_import "${hundun_repository_root}/tools/v04_pdf_import.cpp")
target_link_libraries(v04_pdf_import PRIVATE hundun_v04_core)
target_include_directories(v04_pdf_import PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")

# Frozen 624CF geometry audit, independent of field and parcel migration.
add_executable(v04_624cf_geometry_audit
  "${hundun_repository_root}/tools/v04_624cf_geometry_audit.cpp")
target_link_libraries(v04_624cf_geometry_audit PRIVATE hundun_v04_core)

if(HUNDUN_BUILD_TESTS)
  # Test-only hooks live in a separate core variant so they cannot alter the
  # production executable or its compile/link inputs.
  add_library(hundun_v04_test_core STATIC ${hundun_v04_core_sources})
  hundun_v04_configure_core(hundun_v04_test_core)
  target_compile_definitions(hundun_v04_test_core PRIVATE
    HUNDUN_V04_ENABLE_TEST_ACCESS=1)
  enable_testing()
  add_subdirectory(tests)
endif()

if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_executable(v04_spray_remap "${hundun_repository_root}/tools/v04_spray_remap.cpp")
  target_include_directories(v04_spray_remap PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_link_libraries(v04_spray_remap PRIVATE hundun_v04_core hundun_v04_portable_cantera)
endif()
