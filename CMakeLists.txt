# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

cmake_minimum_required(VERSION 3.21)

file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/VERSION" HUNDUN_PRODUCT_VERSION LIMIT_COUNT 1)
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
option(HUNDUN_BUILD_PORTABLE_CANTERA "Build the standalone Cantera backend" OFF)
option(HUNDUN_ENABLE_REACTING_CANTERA "Connect the verified Cantera backend to product reacting cases" OFF)
set(HUNDUN_CANTERA_PACKAGE_ROOT "" CACHE PATH "Root of the verified Cantera 3.2.0 package")
set(HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM "" CACHE FILEPATH "Synthetic backend conformance mechanism")

set(HUNDUN_DVODE_LIBRARY "" CACHE FILEPATH "DVODE object or library with its linear algebra dependencies")
set(HUNDUN_GFORTRAN_LIBRARY "" CACHE FILEPATH "GNU Fortran runtime for DVODE and random state")

set(hundun_repository_root "${CMAKE_CURRENT_SOURCE_DIR}")
list(APPEND CMAKE_MODULE_PATH "${hundun_repository_root}/cmake")
find_package(MPI 3 REQUIRED COMPONENTS C)
find_package(Threads REQUIRED)
message(STATUS "Compilers: C=${CMAKE_C_COMPILER}, C++=${CMAKE_CXX_COMPILER}")
message(STATUS "MPI C: ${MPI_C_COMPILER} ${MPI_C_LIBRARIES}")
message(STATUS "MPI launcher: ${MPIEXEC_EXECUTABLE}")

if(HUNDUN_ENABLE_HYPRE)
  find_package(HYPRE REQUIRED)
endif()

# The standalone chemistry backend uses the same model files as the solver.
set(hundun_combustion src/models_combustion.cpp)
set(hundun_fields src/models_esf.cpp)
set(hundun_adapter src/models_chemistry_adapter.cpp)
set(hundun_liquid src/models_spray_properties.cpp)
set(hundun_entry src/app_main.cpp)
set(hundun_observer tools/thin_domain_runner.cpp)
set(hundun_coast src/app_coast.cpp)

if(HUNDUN_BUILD_PORTABLE_CANTERA OR HUNDUN_ENABLE_REACTING_CANTERA)
  include("${hundun_repository_root}/cmake/HundunPortableCantera.cmake")
  hundun_configure_cantera_package("${HUNDUN_CANTERA_PACKAGE_ROOT}")
  # The portable option retains the standalone backend. Product linkage is
  # explicit through HUNDUN_ENABLE_REACTING_CANTERA; case admission is separate.
  add_library(hundun_portable_cantera STATIC EXCLUDE_FROM_ALL
    src/models_cantera.cpp ${hundun_combustion} ${hundun_adapter}
    ${hundun_liquid} ${hundun_fields})
  target_include_directories(hundun_portable_cantera PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include")
  target_link_libraries(hundun_portable_cantera PRIVATE
    hundun_third_party_cantera)
endif()
set(hundun_yyjson_root "${hundun_repository_root}/third_party/yyjson")
foreach(hundun_yyjson_file IN ITEMS yyjson.c yyjson.h UPSTREAM.json)
  if(NOT EXISTS "${hundun_yyjson_root}/${hundun_yyjson_file}")
    message(FATAL_ERROR
      "Hundun requires bundled yyjson at the fixed repository path: "
      "${hundun_yyjson_root}/${hundun_yyjson_file}")
  endif()
endforeach()

if(HUNDUN_DVODE_LIBRARY)
  foreach(component IN ITEMS DVODE GFORTRAN)
    set(library "${HUNDUN_${component}_LIBRARY}")
    if(NOT EXISTS "${library}" OR IS_DIRECTORY "${library}")
      message(FATAL_ERROR "COAST requires a valid HUNDUN_${component}_LIBRARY: ${library}")
    endif()
    message(STATUS "COAST ${component}: ${library}")
  endforeach()
  set(hundun_coast_options "-ffp-contract=off;-fno-fast-math")
  set_source_files_properties(${hundun_coast} PROPERTIES
    COMPILE_DEFINITIONS HUNDUN_COAST_RUNTIME=1
    COMPILE_OPTIONS "${hundun_coast_options}")
elseif(HUNDUN_GFORTRAN_LIBRARY)
  message(FATAL_ERROR "Supply HUNDUN_DVODE_LIBRARY with HUNDUN_GFORTRAN_LIBRARY")
else()
  message(STATUS "COAST disabled: set HUNDUN_DVODE_LIBRARY and HUNDUN_GFORTRAN_LIBRARY")
endif()

include(HundunBuildIdentity)

add_library(hundun_build_options INTERFACE)
target_compile_definitions(hundun_build_options INTERFACE
  OMPI_SKIP_MPICXX=1
  MPICH_SKIP_MPICXX=1)
if(HUNDUN_ENABLE_ASAN OR HUNDUN_ENABLE_UBSAN)
  if(NOT CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    message(FATAL_ERROR
      "Sanitizers require a GNU or Clang C++ compiler; found "
      "${CMAKE_CXX_COMPILER_ID}")
  endif()

  set(hundun_sanitizer_flags "")
  if(HUNDUN_ENABLE_ASAN)
    list(APPEND hundun_sanitizer_flags -fsanitize=address)
  endif()
  if(HUNDUN_ENABLE_UBSAN)
    list(APPEND hundun_sanitizer_flags -fsanitize=undefined)
  endif()
  target_compile_options(hundun_build_options INTERFACE
    ${hundun_sanitizer_flags})
  target_link_options(hundun_build_options INTERFACE
    ${hundun_sanitizer_flags})
endif()

set(hundun_solver_sources
  src/common_terminal_audit.c
  src/app_case.cpp
  src/app_driver.cpp
  ${hundun_coast}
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
  ${hundun_combustion}
  ${hundun_fields}
  src/models_tcr.cpp
  src/models_tcr_dynamic.cpp
  src/models_tcr_dyn711.cpp
  src/core_tcr_dynamic.cpp
  ${hundun_adapter}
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
  ${hundun_liquid}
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
  "${hundun_yyjson_root}/yyjson.c")

add_library(hundun_solver STATIC ${hundun_solver_sources})
if(HUNDUN_DVODE_LIBRARY)
  target_link_libraries(hundun_solver PRIVATE "${HUNDUN_DVODE_LIBRARY}" "${HUNDUN_GFORTRAN_LIBRARY}" m)
endif()
target_include_directories(hundun_solver PUBLIC
  "${CMAKE_CURRENT_SOURCE_DIR}/include")
target_include_directories(hundun_solver PRIVATE
  "${hundun_yyjson_root}"
  "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_link_libraries(hundun_solver PUBLIC
  hundun_build_options
  MPI::MPI_C)
target_link_libraries(hundun_solver PRIVATE
  Threads::Threads)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  target_compile_definitions(hundun_solver PRIVATE HUNDUN_REACTING_CANTERA=1)
  target_link_libraries(hundun_solver PRIVATE hundun_portable_cantera)
endif()
if(HUNDUN_ENABLE_HYPRE)
  target_compile_definitions(hundun_solver PRIVATE
    HUNDUN_HAVE_HYPRE=1)
  target_link_libraries(hundun_solver PRIVATE HYPRE::HYPRE)
endif()

# Resolve installed shared dependencies from their configured prefixes.
set(CMAKE_INSTALL_RPATH_USE_LINK_PATH TRUE)
add_executable(hundun ${hundun_entry})
target_link_libraries(hundun PRIVATE hundun_solver)
target_include_directories(hundun PRIVATE "${CMAKE_CURRENT_BINARY_DIR}/generated")
target_compile_definitions(hundun PRIVATE
  HUNDUN_RUNTIME_TARGET_MANIFEST="${HUNDUN_APP_MANIFEST}"
  HUNDUN_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}")

# Benchmark observer for segmented Re=3900 thin-domain runs.  It links the
# production core and has no test-access hooks, so adding the observer cannot
# change the numerical product executable or its compile definitions.
add_executable(thin_domain_runner
  "${hundun_observer}")
target_link_libraries(thin_domain_runner PRIVATE hundun_solver)
target_compile_definitions(thin_domain_runner PRIVATE
  HUNDUN_RUNTIME_TARGET_MANIFEST="${HUNDUN_RUNNER_MANIFEST}")
target_include_directories(thin_domain_runner PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/src")

# Offline, audited GTMC mean-field transfer bridge.  It deliberately writes a
# legacy V1 restart so the first solver step performs backward-Euler history
# recovery instead of treating synthesized history as an exact checkpoint.
add_executable(mesh_restart_import
  "${hundun_repository_root}/tools/mesh_restart_import.cpp")
target_link_libraries(mesh_restart_import PRIVATE hundun_solver)

# Full stochastic current-state migration with explicit method recovery.
add_executable(pdf_import "${hundun_repository_root}/tools/pdf_import.cpp")
target_link_libraries(pdf_import PRIVATE hundun_solver)
target_include_directories(pdf_import PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")

# 624CF geometry audit, independent of field and parcel migration.
add_executable(624cf_geometry_audit
  "${hundun_repository_root}/tools/624cf_geometry_audit.cpp")
target_link_libraries(624cf_geometry_audit PRIVATE hundun_solver)


set(hundun_tools thin_domain_runner mesh_restart_import pdf_import 624cf_geometry_audit)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_executable(spray_remap tools/spray_remap.cpp)
  target_include_directories(spray_remap PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_link_libraries(spray_remap PRIVATE hundun_solver hundun_portable_cantera)
  list(APPEND hundun_tools spray_remap)
endif()
add_custom_target(tools DEPENDS ${hundun_tools})
string(REPLACE ";" "\n" tool_names "${hundun_tools}")
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/tools.list" CONTENT "${tool_names}\n")
install(TARGETS hundun RUNTIME DESTINATION bin COMPONENT runtime)
install(TARGETS ${hundun_tools} RUNTIME DESTINATION bin COMPONENT tools)

if(HUNDUN_BUILD_TESTS)
  include(CTest)
  enable_testing()
  add_subdirectory(tests)
endif()
