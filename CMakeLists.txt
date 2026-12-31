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

set(hundun_iem src/pdf_mix_iem.cpp)
set(hundun_keys src/io_json_keys.cpp)
set(hundun_gas_host
  src/app_supersonic.cpp
  src/io_gas_samples.cpp
  src/io_supersonic_case.cpp
  src/io_supersonic_port.cpp
  src/io_supersonic_mesh.cpp
  src/io_supersonic_solid.cpp
  src/io_case_json.cpp
  src/data_case_hash.cpp
  src/supersonic_state.cpp
  src/discrete_hllc.cpp
  src/thermo_state.cpp
  src/thermo_input.cpp
  src/thermo_transport.cpp
  src/data_case_validation.cpp
  src/bc_supersonic.cpp
  src/mesh_cartesian.cpp
  src/mesh_decomposition.cpp
  src/mesh_focus.cpp
  src/pdf_mix_registry.cpp
  src/chem_volume.cpp
  src/chem_material.cpp)

# Optional AMReX backends share hierarchy management, diagnostics and I/O.
set(hundun_hierarchy
    src/mesh_amrex.cpp
    src/mesh_amrex_transfer.cpp
    src/mesh_amrex_adapt.cpp
    src/io_amrex.cpp
    src/io_amrex_restart.cpp)
option(HUNDUN_AMREX_RUNNER "Build the resident total-energy CUDA application" OFF)
if(HUNDUN_AMREX_RUNNER)
  if(HUNDUN_CUDA_RUNNER OR HUNDUN_CUDA_ONLY OR HUNDUN_ENABLE_CUDA)
    message(FATAL_ERROR "Build each CUDA application in its own build tree")
  endif()
  enable_language(CUDA)
  add_executable(hundun_amrex src/app_amrex.cpp src/device_amrex.cu
    ${hundun_hierarchy} ${hundun_gas_host} ${hundun_keys} ${hundun_iem} third_party/yyjson/yyjson.c)
  include(cmake/amrex_runner.cmake)
  return()
endif()

# Shared host-side inputs, model setup and the sole COAST time loop.
set(hundun_deck_io ${hundun_keys} src/io_coast_case.cpp)
set(hundun_device_host
  src/app_coast.cpp
  src/app_resident.cpp
  src/app_sampling.cpp
  src/app_slabs.cpp
  src/bc_coast.cpp
  src/chem_coast.cpp
  src/device_image.cpp
  src/device_input.cpp
  src/device_material.cpp
  src/device_motion.cpp
  src/flow_start.cpp
  src/io_coast_ports.cpp
  src/io_coast_grid.cpp
  src/io_coast_init.cpp
  src/io_coast_input.cpp
  src/io_coast_mesh.cpp
  src/io_coast_restart.cpp
  src/io_coast_samples.cpp
  src/io_coast_save.cpp
  src/io_coast_screen.cpp
  src/io_coast_start.cpp
  src/io_coast_stats.cpp
  src/io_coast_visit.cpp
  src/io_tcr.cpp
  src/mesh_scan.cpp
  src/mpi_ranges.cpp
  src/pdf_noise.cpp
  src/thermo_coast.cpp)
option(HUNDUN_ENABLE_CUDA "Link resident JL4 gas advancement and single-block CUDA offload" OFF)
option(HUNDUN_CUDA_ONLY "Build just the CUDA operators without MPI or host chemistry libraries" OFF)
option(HUNDUN_CUDA_RUNNER "Build the native MPI/CUDA gas executable without host solvers" OFF)
if((HUNDUN_ENABLE_CUDA AND HUNDUN_CUDA_ONLY) OR
   (HUNDUN_CUDA_RUNNER AND (HUNDUN_ENABLE_CUDA OR HUNDUN_CUDA_ONLY)))
  message(FATAL_ERROR "Select only one CUDA application, runner or library mode")
endif()
if(HUNDUN_ENABLE_CUDA OR HUNDUN_CUDA_ONLY OR HUNDUN_CUDA_RUNNER)
  enable_language(CUDA)
  if(NOT CMAKE_CUDA_COMPILER_ID STREQUAL "NVIDIA")
    message(FATAL_ERROR "CUDA operators require the NVIDIA CUDA compiler")
  endif()
  add_library(hundun_cuda STATIC
    src/device_chem.cu
    src/device_cuda.cu
    src/device_domain.cu
    src/device_drop.cu
    src/device_flow.cu
    src/device_gas.cu
    src/device_gmres.cu
    src/device_monitor.cu
    src/device_partition.cu
    src/device_pdf.cu
    src/device_predict.cu
    src/device_pressure.cu
    src/device_pressure_blocks.cu
    src/device_projection.cu
    src/device_resident.cu
    src/device_sample.cu
    src/device_spray.cu
    src/device_step.cu
    src/device_thermo.cu
  )
  set_target_properties(hundun_cuda PROPERTIES CUDA_STANDARD 17 CUDA_STANDARD_REQUIRED ON
    CUDA_EXTENSIONS OFF POSITION_INDEPENDENT_CODE ON)
  target_compile_options(hundun_cuda PRIVATE --fmad=false --ftz=false --prec-div=true --prec-sqrt=true)
  if(HUNDUN_CUDA_ONLY)
    return()
  elseif(HUNDUN_CUDA_RUNNER)
    add_executable(hundun_gpu src/app_cuda.cpp
      ${hundun_device_host} ${hundun_deck_io} ${hundun_iem} third_party/yyjson/yyjson.c)
    include(cmake/cuda_runner.cmake)
    return()
  endif()
  if(NOT HUNDUN_COAST_IJ_LIBRARY OR NOT HUNDUN_DVODE_LIBRARY OR NOT HUNDUN_GFORTRAN_LIBRARY)
    message(FATAL_ERROR "CUDA advancement needs the COAST IJ and DVODE libraries")
  endif()
endif()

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
set(hundun_combustion src/chem_combustion.cpp)
set(hundun_reactor src/chem_gas_reactor.cpp)
set(hundun_tcr src/pdf_mix_tcr.cpp)
set(hundun_fields src/pdf_ensemble.cpp ${hundun_iem})
set(hundun_adapter src/chem_adapter.cpp)
set(hundun_liquid src/spray_properties.cpp)
set(hundun_entry src/main.cpp)
set(hundun_observer tools/thin_domain_runner.cpp)
set(HUNDUN_COAST_IJ_LIBRARY "" CACHE FILEPATH "MPICH HYPRE library (mixed integers, double precision)")
set(hundun_coast
  ${hundun_device_host}
  src/linsys_ij.cpp
  src/pdf_kerosene.cpp
  src/pdf_moment.cpp
  src/pdf_kerosene_mix.cpp
  src/io_spray_start.cpp
  src/io_spray_history.cpp
  src/io_spray_save.cpp
  src/flow_balance.cpp
  src/flow_inventory.cpp
  src/flow_storage.cpp
  src/spray_coast_injection.cpp
  src/spray_coast_motion.cpp
  src/spray_coast_step.cpp
  src/chem_link.cpp
  src/chem_link_rates.cpp
  src/chem_link_reactor.cpp
  src/thermo_link.cpp
  src/bc_characteristic.cpp
  src/bc_shared.cpp
  src/io_shared_start.cpp
  src/io_shared_history.cpp
  src/pdf_shared.cpp
  src/turb_lilly.cpp
  src/pdf_shared_root.cpp
  src/pdf_shared_filter.cpp
  src/pdf_shared_mix.cpp
  src/chem_phase.cpp
  src/data_remap.cpp
  src/pdf_gas.cpp
  src/app_step.cpp
  src/io_coast_spray.cpp
  src/spray_coast.cpp
  src/chem_coast_kerosene.cpp)

if(HUNDUN_BUILD_PORTABLE_CANTERA OR HUNDUN_ENABLE_REACTING_CANTERA)
  include("${hundun_repository_root}/cmake/HundunPortableCantera.cmake")
  hundun_configure_cantera_package("${HUNDUN_CANTERA_PACKAGE_ROOT}")
  # The portable option retains the standalone backend. Product linkage is
  # explicit through HUNDUN_ENABLE_REACTING_CANTERA; case admission is separate.
  add_library(hundun_portable_cantera STATIC EXCLUDE_FROM_ALL
    src/chem_cantera.cpp ${hundun_combustion} ${hundun_adapter}
    ${hundun_liquid} ${hundun_fields})
  target_include_directories(hundun_portable_cantera PUBLIC
    "${CMAKE_CURRENT_SOURCE_DIR}/include" PRIVATE ${MPI_C_INCLUDE_DIRS})
  # Shared case declarations include mpi.h. The portable backend itself
  # does not call MPI or require the deprecated C++ bindings.
  target_compile_definitions(hundun_portable_cantera PRIVATE
    OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)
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
  set_source_files_properties(${hundun_tcr} ${hundun_coast} ${hundun_iem} ${hundun_reactor} PROPERTIES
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
  ${hundun_gas_host}
  src/data_terminal_audit.c
  src/app_case.cpp
  src/io_case_compile.cpp
  src/io_case_material.cpp
  src/io_case_decode.cpp
  src/io_case_encode.cpp
  src/io_case_files.cpp
  src/app_driver.cpp
  src/app_gas.cpp
  src/app_prepare.cpp
  src/io_combustor.cpp
  src/io_mixture.cpp
  src/io_obstacles.cpp
  src/io_wall_zones.cpp
  src/io_internal_inlets.cpp
  src/io_inlet.cpp
  src/io_spray_input.cpp
  src/io_pressure_case.cpp
  src/io_density_case.cpp
  src/chem_gas.cpp
  ${hundun_reactor}
  ${hundun_coast}
  ${hundun_deck_io}
  src/app_mesh.cpp
  src/io_mesh_blocks.cpp
  src/bc_markers.cpp
  src/io_markers.cpp
  src/io_block_plan.cpp
  src/mpi_face.cpp
  src/app_run.cpp
  src/io_case_inputs.cpp
  src/io_initial_field.cpp
  src/io_initial_profile.cpp
  src/app_import.cpp
  src/app_failure_report.cpp
  src/app_evidence_detail.cpp
  src/app_identity.cpp
  src/mpi_runtime.cpp
  src/bc_apply.cpp
  src/bc_compile.cpp
  src/bc_nscbc.cpp
  src/bc_solid.cpp
  src/bc_conduction.cpp
  src/bc_thermo.cpp
  src/bc_time.cpp
  src/data_arena.cpp
  src/data_execution_graph.cpp
  src/data_field_registry.cpp
  src/app_init_driver.cpp
  src/app_init_fields.cpp
  src/app_init_restart.cpp
  src/app_init_state.cpp
  src/app_init_velocity.cpp
  src/app_trial.cpp
  src/bc_plan.cpp
  src/bc_trial.cpp
  src/data_plan_build.cpp
  src/data_plan_fields.cpp
  src/data_plan_graph.cpp
  src/data_plan_memory.cpp
  src/data_plan_options.cpp
  src/data_plan_restart.cpp
  src/data_plan_view.cpp
  src/data_trial_fields.cpp
  src/data_trial_observation.cpp
  src/data_trial_pressure.cpp
  src/data_trial_state.cpp
  src/data_trial_timing.cpp
  src/data_trial_views.cpp
  src/flow_cn_balance.cpp
  src/flow_cn_mixture.cpp
  src/flow_cn_momentum.cpp
  src/flow_cn_passive.cpp
  src/flow_cn_pressure.cpp
  src/flow_cn_rates.cpp
  src/flow_cn_scalars.cpp
  src/flow_cn_step.cpp
  src/flow_trial_candidate.cpp
  src/flow_trial_correct.cpp
  src/flow_trial_direction.cpp
  src/flow_trial_finish.cpp
  src/flow_trial_linear.cpp
  src/flow_trial_momentum.cpp
  src/flow_trial_observation.cpp
  src/flow_trial_publish.cpp
  src/flow_trial_residual.cpp
  src/flow_trial_search.cpp
  src/flow_trial_sources.cpp
  src/io_trial_snapshot.cpp
  src/pdf_cn_flux.cpp
  src/pdf_trial_step.cpp
  src/pdf_trial_transport.cpp
  src/thermo_trial.cpp
  src/thermo_trial_failure.cpp
  src/thermo_trial_predict.cpp
  src/spray_advance.cpp
  src/spray_state.cpp
  src/data_resource_contract.cpp
  src/data_revision.cpp
  src/data_status.cpp
  src/app_advance.cpp
  src/data_transaction.cpp
  src/mesh_ibm_import.cpp
  src/mesh_ibm_plan.cpp
  src/mesh_ibm_reconstruction.cpp
  src/mesh_ibm_surface.cpp
  src/mesh_ibm_topology.cpp
  src/mesh_stl_scan.cpp
  ${hundun_combustion}
  ${hundun_fields}
  ${hundun_tcr}
  ${hundun_adapter}
  src/spray_exchange_batch.cpp
  src/spray_exchange_routing.cpp
  src/spray_exchange_owner.cpp
  src/chem_portable_composition.cpp
  src/spray_step.cpp
  src/breakup_parcel.cpp
  src/spray_sgs.cpp
  src/spray_sgs_step.cpp
  src/spray_remap.cpp
  src/spray_mechanics.cpp
  src/spray_migration.cpp
  src/spray_meter.cpp
  src/spray_parcel.cpp
  src/spray_sites.cpp
  src/spray_block.cpp
  src/spray_source.cpp
  src/spray_transaction.cpp
  src/evap_transfer.cpp
  ${hundun_liquid}
  src/spray_film_bridge.cpp
  src/spray_events.cpp
  src/mpi_cpu.cpp
  src/mpi_halo.cpp
  src/mpi_ibm_donor.cpp
  src/data_contribution.cpp
  src/data_derived.cpp
  src/discrete_muscl.cpp
  src/discrete_quadrature.cpp
  src/discrete_teno.cpp
  src/discrete_contact.cpp
  src/mpi_supersonic.cpp
  src/bc_wall_pressure.cpp
  src/discrete_viscous.cpp
  src/discrete_channel.cpp
  src/supersonic_les.cpp
  src/supersonic_wall.cpp
  src/supersonic_sweep.cpp
  src/supersonic_step.cpp
  src/supersonic_drops.cpp
  src/io_supersonic_drops.cpp
  src/supersonic_acoustic.cpp
  src/io_supersonic_velocity.cpp
  src/io_supersonic_restart.cpp
  src/io_supersonic_layout.cpp
  src/io_supersonic_output.cpp
  src/io_block_fields.cpp
  src/io_block_seed.cpp
  src/app_blocks.cpp
  src/supersonic_blocks.cpp
  src/chem_blocks.cpp
  src/pdf_blocks.cpp
  src/pdf_block_transport.cpp
  src/io_block_pdf.cpp
  src/flow_block_predict.cpp
  src/flow_block_pressure.cpp
  src/flow_block_stages.cpp
  src/supersonic_gradients.cpp
  src/supersonic_diffusion.cpp
  src/io_supersonic_balance.cpp
  src/io_supersonic_profile.cpp
  src/turb_vreman.cpp
  src/turb_wale.cpp
  src/turb_smag.cpp
  src/turb_sgs.cpp
  src/turb_wall_function.cpp
  src/io_service_plan.cpp
  src/io_restart.cpp
  src/io_visit.cpp
  src/io_legacy.cpp
  src/io_screen.cpp
  src/io_monitor.cpp
  src/io_evidence.cpp
  src/discrete_cartesian.cpp
  src/bc_candidate.cpp
  src/discrete_diffusion.cpp
  src/flow_enthalpy.cpp
  src/flow_equations.cpp
  src/flow_face_flux.cpp
  src/linsys_hypre.cpp
  src/flow_ibm_force.cpp
  src/flow_ibm_equations.cpp
  src/flow_ibm_pressure.cpp
  src/flow_initialization.cpp
  src/device_run.cpp
  src/linsys_bicgstab.cpp
  src/linsys_fgmres.cpp
  src/linsys_krylov.cpp
  src/linsys_krylov_ops.cpp
  src/linsys_pcg.cpp
  src/linsys_state.cpp
  src/linsys_mg.cpp
  src/linsys_mg_apply.cpp
  src/linsys_mg_coarse.cpp
  src/linsys_mg_coefficients.cpp
  src/linsys_mg_cycle.cpp
  src/linsys_mg_plan.cpp
  src/linsys_mg_point.cpp
  src/linsys_mg_smooth.cpp
  src/linsys_mg_transfer.cpp
  src/linsys_mg_workspace.cpp
  src/flow_momentum.cpp
  src/flow_energy_binding.cpp
  src/flow_energy_blocks.cpp
  src/flow_energy_enthalpy.cpp
  src/flow_energy_flux.cpp
  src/flow_energy_response.cpp
  src/flow_energy_schur.cpp
  src/flow_piso_binding.cpp
  src/flow_piso_boundary.cpp
  src/flow_piso_candidate.cpp
  src/flow_piso_commit.cpp
  src/flow_piso_convergence.cpp
  src/flow_piso_correction.cpp
  src/flow_piso_coupled.cpp
  src/flow_piso_flux.cpp
  src/flow_piso_identity.cpp
  src/flow_piso_operator.cpp
  src/flow_piso_predictor.cpp
  src/flow_piso_publish.cpp
  src/flow_piso_stage.cpp
  src/flow_piso.cpp
  src/flow_pressure.cpp
  src/flow_pressure_energy.cpp
  src/mpi_reduce.cpp
  src/flow_species.cpp
  src/flow_diffusion.cpp
  src/thermo_predictor.cpp
  src/thermo_predict_audit.cpp
  src/thermo_predict_checks.cpp
  src/thermo_predict_donor.cpp
  src/thermo_predict_high.cpp
  src/thermo_predict_limit.cpp
  src/thermo_predict_low.cpp
  src/thermo_reference.cpp
  src/thermo_rates.cpp
  "${hundun_yyjson_root}/yyjson.c")

add_library(hundun_solver STATIC ${hundun_solver_sources})
option(HUNDUN_ENABLE_AMREX "Enable the optional Cartesian mesh hierarchy" OFF)
if(HUNDUN_ENABLE_AMREX)
  find_package(MPI REQUIRED COMPONENTS CXX)
  find_package(AMReX CONFIG REQUIRED)
  if(NOT AMReX_MPI_FOUND OR NOT TARGET AMReX::amrex_3d)
    message(FATAL_ERROR "AMReX needs three dimensions, double precision and MPI")
  endif()
  if(AMReX_CUDA_FOUND OR AMReX_HIP_FOUND OR AMReX_SYCL_FOUND)
    message(FATAL_ERROR "Use a CPU AMReX build here or select HUNDUN_AMREX_RUNNER for CUDA")
  endif()
  target_sources(hundun_solver PRIVATE ${hundun_hierarchy}
    src/mesh_amrex_flux.cpp src/mesh_amrex_source.cpp src/mesh_amrex_transport.cpp
    src/mesh_amrex_surface.cpp src/mesh_amrex_projection.cpp src/mesh_amrex_pressure.cpp
    src/mesh_amrex_correct.cpp
    src/mesh_amrex_stencil.cpp src/mesh_amrex_pdf.cpp src/mesh_amrex_pdf_step.cpp
    src/io_amrex_pdf.cpp src/mesh_amrex_filter.cpp src/mesh_amrex_root.cpp
    src/io_amrex_spray.cpp src/spray_energy.cpp src/spray_cell.cpp src/mesh_amrex_drops.cpp
    src/io_amrex_drops.cpp src/mesh_amrex_orifice.cpp
    src/mesh_amrex_thermal.cpp src/mesh_amrex_energy.cpp src/discrete_material.cpp
    src/thermo_stream.cpp src/mesh_amrex_stream.cpp src/io_amrex_stream.cpp)
  target_compile_definitions(hundun_solver PRIVATE HUNDUN_AMREX=1)
  target_link_libraries(hundun_solver PRIVATE AMReX::amrex_3d)
endif()
if(HUNDUN_ENABLE_CUDA)
  target_compile_definitions(hundun_solver PRIVATE HUNDUN_CUDA=1)
  target_link_libraries(hundun_solver PRIVATE hundun_cuda)
endif()
if(HUNDUN_DVODE_LIBRARY)
  if(HUNDUN_COAST_IJ_LIBRARY)
    if(NOT EXISTS "${HUNDUN_COAST_IJ_LIBRARY}" OR HUNDUN_ENABLE_HYPRE)
      message(FATAL_ERROR "Choose one HYPRE installation and verify the COAST IJ mixed-index ABI")
    endif()
    target_compile_definitions(hundun_solver PRIVATE HUNDUN_COAST_IJ=1)
    target_link_libraries(hundun_solver PRIVATE "${HUNDUN_COAST_IJ_LIBRARY}")
  endif()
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
  Threads::Threads ${CMAKE_DL_LIBS})
if(HUNDUN_ENABLE_REACTING_CANTERA)
  target_compile_definitions(hundun_solver PRIVATE HUNDUN_REACTING_CANTERA=1)
  target_link_libraries(hundun_solver PRIVATE hundun_portable_cantera hundun_third_party_cantera)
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

set(hundun_tools thin_domain_runner mesh_restart_import pdf_import)
if(HUNDUN_ENABLE_AMREX)
  add_executable(amr_view src/app_amrex_view.cpp)
  target_include_directories(amr_view PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/src")
  target_link_libraries(amr_view PRIVATE hundun_solver AMReX::amrex_3d)
  list(APPEND hundun_tools amr_view)
endif()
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
set(hundun_gas_tools tools/gas_case.py tools/gas_cache.py tools/gas_accel.py tools/gas_kinetix.py tools/gas_codegen.py tools/gas_table.py tools/gas_convert.py tools/gas_fields.py)
foreach(script IN LISTS hundun_gas_tools)
  get_filename_component(filename "${script}" NAME)
  configure_file("${script}" "gas/${filename}" COPYONLY)
  list(APPEND gas_names "${filename}")
endforeach()
string(REPLACE ";" "\n" gas_names "${gas_names}")
file(GENERATE OUTPUT "${CMAKE_CURRENT_BINARY_DIR}/generated/gas.list" CONTENT "${gas_names}\n")
install(FILES ${hundun_gas_tools} DESTINATION share/hundun/gas COMPONENT runtime)
install(TARGETS ${hundun_tools} RUNTIME DESTINATION bin COMPONENT tools)

if(HUNDUN_BUILD_TESTS)
  include(CTest)
  enable_testing()
  add_subdirectory(tests)
endif()
