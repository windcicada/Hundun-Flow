# SPDX-License-Identifier: Apache-2.0
# Developed by WANG YUDONG | Email: wangyudong@buaa.edu.cn | Github/Wechat: windcicada | Year.M: 2026.09

find_program(HUNDUN_V04_PYTHON_EXECUTABLE
  NAMES python3.6 python3
  REQUIRED)
add_test(NAME v04_hot_report
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/hot_report_test.py")
set_tests_properties(v04_hot_report PROPERTIES TIMEOUT 30)
add_test(NAME v04_input_catalog
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/input_test.py"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/input.py")
set_tests_properties(v04_input_catalog PROPERTIES TIMEOUT 15)
add_test(NAME v04_reaction_selection
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/reaction_selection_test.py"
    "$<TARGET_FILE:hundun>")
set_tests_properties(v04_reaction_selection PROPERTIES TIMEOUT 90 PROCESSORS 1)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_test(NAME v04_pasr_pure
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/pasr_pure_test.py" "$<TARGET_FILE:hundun>")
  set_tests_properties(v04_pasr_pure PROPERTIES TIMEOUT 90 PROCESSORS 1)
  add_test(NAME v04_pasr_distribution
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/pasr_distribution_test.py"
      "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
      "${MPIEXEC_PREFLAGS}" "${MPIEXEC_POSTFLAGS}")
  set_tests_properties(v04_pasr_distribution PROPERTIES TIMEOUT 180 PROCESSORS 4 RUN_SERIAL TRUE
    ENVIRONMENT "HF_P1_TEST=1")
endif()

add_executable(v04_models_tcr_dynamic_test unit/models_tcr_dynamic_test.cpp)
target_include_directories(v04_models_tcr_dynamic_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_tcr_dynamic_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_tcr_dynamic COMMAND v04_models_tcr_dynamic_test)
add_executable(v04_dynamic_filter_test mpi/dynamic_filter_test.cpp)
target_link_libraries(v04_dynamic_filter_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count 1 2 4)
  add_test(NAME v04_dynamic_filter_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_dynamic_filter_test>")
  set_tests_properties(v04_dynamic_filter_mpi_${rank_count} PROPERTIES TIMEOUT 90 PROCESSORS ${rank_count})
endforeach()
add_executable(v04_models_tcr_dyn711_test unit/models_tcr_dyn711_test.cpp)
target_include_directories(v04_models_tcr_dyn711_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_tcr_dyn711_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_tcr_dyn711 COMMAND v04_models_tcr_dyn711_test)
add_executable(v04_gas_tcr_probe integration/gas_tcr_probe.cpp)
target_include_directories(v04_gas_tcr_probe PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_gas_tcr_probe PRIVATE hundun_v04_core)

# Retain the original RED executable name for reproducible historical commands.
# The corrected method is now an ordinary acceptance suite, never WILL_FAIL.
add_executable(v04_product_scalar_contract_experiment
  integration/product_scalar_contract_experiment.cpp)
target_link_libraries(v04_product_scalar_contract_experiment PRIVATE hundun_v04_core)
set(scalar_contract_timeout 180)
if(HUNDUN_ENABLE_ASAN OR HUNDUN_ENABLE_UBSAN)
  # The IBM fixture advances four fields/problems under full instrumentation;
  # allow debug checking time without changing any numerical acceptance rule.
  set(scalar_contract_timeout 600)
endif()
foreach(rank_count IN ITEMS 1 2 4)
  foreach(scenario IN ITEMS uniform stretched near_pure open variable ibm restart capacity capacity_ranges signed isothermal_contact)
    set(scalar_arguments)
    if(scenario STREQUAL "stretched")
      set(scalar_arguments --stretched)
    elseif(scenario STREQUAL "near_pure")
      set(scalar_arguments --near-pure)
    elseif(scenario STREQUAL "open")
      set(scalar_arguments --open)
    elseif(scenario STREQUAL "variable")
      set(scalar_arguments --stretched --variable-thermo)
    elseif(scenario STREQUAL "ibm")
      set(scalar_arguments --ibm)
    elseif(scenario STREQUAL "restart")
      set(scalar_arguments --stretched --restart)
    elseif(scenario STREQUAL "capacity")
      set(scalar_arguments --capacity)
    elseif(scenario STREQUAL "capacity_ranges")
      set(scalar_arguments --capacity-ranges)
    elseif(scenario STREQUAL "isothermal_contact")
      set(scalar_arguments --isothermal-contact)
    elseif(scenario STREQUAL "signed")
      set(scalar_arguments --stretched --signed)
    endif()
    add_test(NAME v04_scalar_contract_${scenario}_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${rank_count}
        ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_scalar_contract_experiment>"
        ${MPIEXEC_POSTFLAGS} ${scalar_arguments})
    set_tests_properties(v04_scalar_contract_${scenario}_mpi_${rank_count}
      PROPERTIES PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT ${scalar_contract_timeout}
        LABELS "scalar-conservation")
  endforeach()
endforeach()

add_test(NAME v04_solver_observation_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/solver_observe_cli_test.py"
    "${hundun_repository_root}/tools/v04_solver_observe.py")
set_tests_properties(v04_solver_observation_cli PROPERTIES TIMEOUT 30)
add_test(NAME v04_solver_mg_observation_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/solver_observe_mg_cli_test.py"
    "${hundun_repository_root}/tools/v04_solver_observe.py")
set_tests_properties(v04_solver_mg_observation_cli PROPERTIES TIMEOUT 30)
add_test(NAME v04_solver_fgmres_observation_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/solver_observe_recovery_cli_test.py"
    "${hundun_repository_root}/tools/v04_solver_observe.py")
set_tests_properties(v04_solver_fgmres_observation_cli PROPERTIES TIMEOUT 30)

add_executable(v04_mpi_observer_probe mpi/mpi_observer_probe.c)
target_link_libraries(v04_mpi_observer_probe PRIVATE MPI::MPI_C ${CMAKE_DL_LIBS})
add_library(v04_mpi_observer SHARED "${hundun_repository_root}/tools/v04_mpi_observer.c")
target_link_libraries(v04_mpi_observer PRIVATE MPI::MPI_C ${CMAKE_DL_LIBS})
add_test(NAME v04_mpi_observer_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/integration/mpi_observer_cli_test.py"
          "${MPIEXEC_EXECUTABLE}" "$<TARGET_FILE:v04_mpi_observer>"
          "$<TARGET_FILE:v04_mpi_observer_probe>")
set_tests_properties(v04_mpi_observer_cli PROPERTIES PROCESSORS 2 TIMEOUT 45)
add_test(NAME v04_performance_observation_accounting
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${hundun_repository_root}/tools/v04_performance_observe.py" --self-test)

add_test(NAME v04_thin_domain_runner_self_test
  COMMAND $<TARGET_FILE:v04_thin_domain_runner> --self-test)
set_tests_properties(v04_thin_domain_runner_self_test PROPERTIES TIMEOUT 30)

foreach(rank_count IN ITEMS 1 2)
  add_test(NAME v04_mesh_restart_import_cli_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/mesh_restart_import_cli_test.py"
      --binary "$<TARGET_FILE:v04_mesh_restart_import>"
      --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}"
      --case-template "${CMAKE_CURRENT_SOURCE_DIR}/data/case_minimal_valid.json"
      --thermo "${CMAKE_CURRENT_SOURCE_DIR}/data/gtmc_hundun_thermophysics.d")
  set_tests_properties(v04_mesh_restart_import_cli_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 180 RUN_SERIAL TRUE
    LABELS "gtmc-transfer")
endforeach()

add_library(v04_runner_log_failure_probe SHARED support/runner_log_failure_probe.c)
target_link_libraries(v04_runner_log_failure_probe PRIVATE ${CMAKE_DL_LIBS})
add_test(NAME v04_runner_log_completion_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_log_close_cli_test.py"
    --binary "$<TARGET_FILE:v04_thin_domain_runner>"
    --probe "$<TARGET_FILE:v04_runner_log_failure_probe>"
    --mpi "${MPIEXEC_EXECUTABLE}" --ranks 2)
set_tests_properties(v04_runner_log_completion_mpi_2 PROPERTIES
  PROCESSORS 2 TIMEOUT 180 RUN_SERIAL TRUE LABELS io_failure_audit)
add_test(NAME v04_runner_mg_log_completion_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_log_close_cli_test.py"
    --binary "$<TARGET_FILE:v04_thin_domain_runner>"
    --probe "$<TARGET_FILE:v04_runner_log_failure_probe>"
    --mpi "${MPIEXEC_EXECUTABLE}" --ranks 2 --mg-only)
set_tests_properties(v04_runner_mg_log_completion_mpi_2 PROPERTIES
  PROCESSORS 2 TIMEOUT 120 RUN_SERIAL TRUE LABELS io_failure_audit)
add_test(NAME v04_runner_fgmres_log_completion_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_log_close_cli_test.py"
    --binary "$<TARGET_FILE:v04_thin_domain_runner>"
    --probe "$<TARGET_FILE:v04_runner_log_failure_probe>"
    --mpi "${MPIEXEC_EXECUTABLE}" --ranks 2 --fgmres-only)
set_tests_properties(v04_runner_fgmres_log_completion_mpi_2 PROPERTIES
  PROCESSORS 2 TIMEOUT 120 RUN_SERIAL TRUE LABELS io_failure_audit)

add_test(NAME v04_target_identity
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/integration/target_identity_test.py"
          --cmake "${CMAKE_COMMAND}"
          --module "${hundun_repository_root}/cmake/HundunTargetIdentity.cmake")
set_tests_properties(v04_target_identity PROPERTIES TIMEOUT 30)

add_test(NAME v04_app_failure_hint_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/app_failure_hint_cli_test.py"
    --binary "$<TARGET_FILE:hundun>")
set_tests_properties(v04_app_failure_hint_cli PROPERTIES TIMEOUT 45)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_app_restart_policy_cli_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/app_restart_policy_cli_test.py"
      --binary "$<TARGET_FILE:hundun>" --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}")
  set_tests_properties(v04_app_restart_policy_cli_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 120)
  add_test(NAME v04_runner_checkpoint_allocation_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_checkpoint_cli_test.py"
      --binary "$<TARGET_FILE:v04_thin_domain_runner>"
      --probe "$<TARGET_FILE:v04_checkpoint_allocation_probe>"
      --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}" --first-only)
  set_tests_properties(v04_runner_checkpoint_allocation_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 LABELS allocation_audit)
endforeach()

add_test(NAME v04_runner_visit_allocation_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_checkpoint_cli_test.py"
    --binary "$<TARGET_FILE:v04_thin_domain_runner>"
    --probe "$<TARGET_FILE:v04_checkpoint_allocation_probe>"
    --mpi "${MPIEXEC_EXECUTABLE}" --ranks 2 --visit)
set_tests_properties(v04_runner_visit_allocation_mpi_2 PROPERTIES
  # Exhaustive rank-0/rank-1 injection starts a fresh MPI job at every site.
  # The Release ABI1 build needs about 354 s for 124 launches; each launch
  # retains the harness's independent 40 s failure timeout.
  PROCESSORS 2 TIMEOUT 480 LABELS allocation_audit)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_runner_mg_profile_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_mg_profile_cli_test.py"
      --binary "$<TARGET_FILE:v04_thin_domain_runner>"
      --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}")
  set_tests_properties(v04_runner_mg_profile_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 180 RUN_SERIAL TRUE)
  add_test(NAME v04_runner_fgmres_recovery_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_mg_profile_cli_test.py"
      --binary "$<TARGET_FILE:v04_thin_domain_runner>"
      --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}" --fgmres-recovery)
  set_tests_properties(v04_runner_fgmres_recovery_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 180 RUN_SERIAL TRUE)
  add_test(NAME v04_runner_statistics_epoch_mpi_${rank_count}
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_statistics_epoch_test.py"
      --binary "$<TARGET_FILE:v04_thin_domain_runner>"
      --mpi "${MPIEXEC_EXECUTABLE}" --ranks "${rank_count}")
  set_tests_properties(v04_runner_statistics_epoch_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 180)
endforeach()

add_test(NAME v04_runner_cfl_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_cfl_cli_test.py"
    --native "$<TARGET_FILE:hundun>" --runner "$<TARGET_FILE:v04_thin_domain_runner>"
    --mpi "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_runner_cfl_mpi_2 PROPERTIES PROCESSORS 2 TIMEOUT 180)
add_test(NAME v04_runner_cfl_band_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/runner_cfl_cli_test.py"
    --native "$<TARGET_FILE:hundun>" --runner "$<TARGET_FILE:v04_thin_domain_runner>"
    --mpi "${MPIEXEC_EXECUTABLE}" --cfl-band)
set_tests_properties(v04_runner_cfl_band_mpi_2 PROPERTIES PROCESSORS 2 TIMEOUT 180)

add_test(NAME v04_evidence_workflow
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${hundun_repository_root}/tools/v04_evidence_validate.py"
          self-test)
add_test(NAME v04_reference_spray_inventory
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/integration/reference_spray_test.py"
          "${hundun_repository_root}/tools/v04_spray_inventory.py")
set_tests_properties(v04_reference_spray_inventory PROPERTIES TIMEOUT 30)
add_test(NAME v04_evidence_v4_product_validator
  COMMAND "${CMAKE_COMMAND}"
          "-DPRODUCT=$<TARGET_FILE:hundun>"
          "-DPYTHON=${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "-DVALIDATOR=${hundun_repository_root}/tools/v04_evidence_validate.py"
          "-DPROBE_ROOT=${CMAKE_CURRENT_BINARY_DIR}/v04-evidence-v4-product-validator"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/integration/evidence_v3_product_validator_test.cmake")
set_tests_properties(v04_evidence_v4_product_validator PROPERTIES TIMEOUT 120)
add_test(NAME v04_app_cli_continuity_witness
  COMMAND "${CMAKE_COMMAND}"
          "-DPRODUCT=$<TARGET_FILE:hundun>"
          "-DCASE_JSON=${CMAKE_CURRENT_SOURCE_DIR}/data/case_minimal_valid.json"
          "-DTHERMOPHYSICS=${CMAKE_CURRENT_SOURCE_DIR}/data/thermophysics.d"
          "-DSOURCE_ROOT=${hundun_repository_root}"
          "-DPROBE_ROOT=${CMAKE_CURRENT_BINARY_DIR}/v04-app-cli-continuity-witness"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/integration/app_cli_continuity_witness_test.cmake")
set_tests_properties(v04_app_cli_continuity_witness PROPERTIES TIMEOUT 120)
add_test(NAME v04_evidence_performance_policy
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${hundun_repository_root}/tools/v04_evidence_validate.py"
          policy
          "${hundun_repository_root}/docs/verification/v0.4-re3900-performance-policy.json")
add_test(NAME v04_literature_workflow
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${hundun_repository_root}/tools/v04_literature_extract.py"
          self-test)
add_test(NAME v04_literature_partial_receipt
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${hundun_repository_root}/tools/v04_literature_extract.py"
          receipt-validate
          "${hundun_repository_root}/docs/verification/v0.4-literature-data-receipt-r4-partial.json"
          --historical --relocate-root "/home/wyf/code_dev/hundun-flow=${hundun_repository_root}"
          --artifact-store "${hundun_repository_root}/docs/verification/literature-r4-artifacts"
          --json)
add_test(NAME v04_literature_receipt_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "${CMAKE_CURRENT_SOURCE_DIR}/integration/literature_receipt_cli_test.py")
set_tests_properties(v04_literature_receipt_cli PROPERTIES TIMEOUT 30)

add_executable(v04_product_mg_capacity_mpi_test mpi/product_mg_capacity_mpi_test.cpp)
add_executable(v04_product_restart_storage_mpi_test mpi/product_restart_storage_mpi_test.cpp)
target_link_libraries(v04_product_restart_storage_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_restart_storage_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_restart_storage_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_restart_storage_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 90)
endforeach()
target_link_libraries(v04_product_mg_capacity_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_mg_capacity_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_mg_capacity_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_mg_capacity_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 90)
endforeach()

add_executable(v04_product_allocation_failure_mpi_test mpi/product_allocation_failure_mpi_test.cpp)
target_link_libraries(v04_product_allocation_failure_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_product_allocation_failure_mpi_test PRIVATE
  HUNDUN_V04_TEST_DATA_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/data")
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_allocation_failure_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_allocation_failure_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_allocation_failure_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 30)
  add_test(NAME v04_product_arena_budget_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_allocation_failure_mpi_test>"
            ${MPIEXEC_POSTFLAGS} --arena-budget)
  set_tests_properties(v04_product_arena_budget_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 30 LABELS "allocation_audit")
  add_test(NAME v04_restart_writer_allocations_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_allocation_failure_mpi_test>"
            ${MPIEXEC_POSTFLAGS} --writer-allocations)
  set_tests_properties(v04_restart_writer_allocations_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 120 LABELS "allocation_audit")
  foreach(operation IN ITEMS compile create initialize initialize_restart read_restart)
    foreach(geometry IN ITEMS cartesian immersed cartesian-scalars)
      set(allocation_test v04_product_${operation}_allocations_${geometry}_mpi_${rank_count})
      add_test(NAME ${allocation_test}
        COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
                ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_allocation_failure_mpi_test>"
                ${MPIEXEC_POSTFLAGS} 0 -1 ${operation} ${geometry})
      # Sweep actual allocations, not hard-coded ordinals tied to one build.
      # This is a correctness audit, never a performance timing sample.
      set_tests_properties(${allocation_test} PROPERTIES
        PROCESSORS "${rank_count}" TIMEOUT 1800 LABELS "allocation_audit")
    endforeach()
  endforeach()
endforeach()

add_executable(v04_product_memory_profile_mpi_test
  mpi/product_allocation_failure_mpi_test.cpp)
target_link_libraries(v04_product_memory_profile_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_product_memory_profile_mpi_test PRIVATE
  HUNDUN_V04_TEST_DATA_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/data")
foreach(rank_count IN ITEMS 1 2 4)
  foreach(geometry IN ITEMS cartesian immersed cartesian-scalars immersed-scalars)
    add_test(NAME v04_product_memory_profile_${geometry}_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
              ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_memory_profile_mpi_test>"
              ${MPIEXEC_POSTFLAGS} --memory-profile ${geometry})
    set_tests_properties(v04_product_memory_profile_${geometry}_mpi_${rank_count}
      PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120)
  endforeach()
endforeach()

add_executable(v04_core_status_test
  unit/core_status_test.cpp)
target_link_libraries(v04_core_status_test PRIVATE hundun_v04_test_core)

add_test(NAME v04_core_status COMMAND v04_core_status_test)

add_executable(v04_app_mpi_runtime_test
  unit/app_mpi_runtime_test.cpp)
target_link_libraries(v04_app_mpi_runtime_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_app_mpi_runtime COMMAND v04_app_mpi_runtime_test)

add_executable(v04_public_headers_test
  unit/public_headers_test.cpp)
target_link_libraries(v04_public_headers_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_public_headers COMMAND v04_public_headers_test)

add_executable(v04_models_chemistry_test unit/models_chemistry_test.cpp)
target_include_directories(v04_models_chemistry_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../include")
add_test(NAME v04_models_chemistry COMMAND v04_models_chemistry_test)

add_executable(v04_models_chemistry_adapter_test unit/models_chemistry_adapter_test.cpp)
target_include_directories(v04_models_chemistry_adapter_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_chemistry_adapter_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_chemistry_adapter COMMAND v04_models_chemistry_adapter_test)
set_tests_properties(v04_models_chemistry_adapter PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_properties_test unit/models_spray_properties_test.cpp)
target_include_directories(v04_models_spray_properties_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_properties_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_spray_properties COMMAND v04_models_spray_properties_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset"
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-beta.asset")
set_tests_properties(v04_models_spray_properties PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_film_bridge_test unit/models_spray_film_bridge_test.cpp)
target_include_directories(v04_models_spray_film_bridge_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_film_bridge_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_spray_film_bridge COMMAND v04_models_spray_film_bridge_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset")
set_tests_properties(v04_models_spray_film_bridge PROPERTIES TIMEOUT 15)

add_executable(v04_product_spray_advance_test mpi/product_spray_advance_test.cpp)
target_include_directories(v04_product_spray_advance_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_product_spray_advance_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(spray_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_spray_advance_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      ${MPIEXEC_PREFLAGS} $<TARGET_FILE:v04_product_spray_advance_test>
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_spray_advance_mpi_${spray_ranks} PROPERTIES TIMEOUT 30)
  foreach(spray_boundary IN ITEMS 1 2 3 4)
    add_test(NAME v04_product_spray_boundary_${spray_boundary}_mpi_${spray_ranks}
      COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:v04_product_spray_advance_test>
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset"
        ${spray_boundary} ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_product_spray_boundary_${spray_boundary}_mpi_${spray_ranks} PROPERTIES TIMEOUT 30)
  endforeach()
endforeach()

# Small portable validation cases: each manifest configuration is one test.
# No Allrun, repetitions or implicit resource escalation.
foreach(portable_validation IN ITEMS v1 v2 v2_tab)
  add_executable(v04_portable_${portable_validation} validation/portable_${portable_validation}.cpp)
  target_include_directories(v04_portable_${portable_validation} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(v04_portable_${portable_validation} PRIVATE hundun_v04_test_core MPI::MPI_C)
  file(READ "${CMAKE_CURRENT_SOURCE_DIR}/validation/portable_${portable_validation}_manifest.json" portable_manifest)
  string(JSON portable_cases LENGTH "${portable_manifest}" cases)
  math(EXPR portable_last "${portable_cases}-1")
  foreach(portable_case RANGE ${portable_last})
    string(JSON portable_id GET "${portable_manifest}" cases ${portable_case} id)
    string(JSON portable_timeout GET "${portable_manifest}" cases ${portable_case} timeout_s)
    string(JSON portable_ranks GET "${portable_manifest}" cases ${portable_case} ranks)
    string(JSON portable_argc LENGTH "${portable_manifest}" cases ${portable_case} argv)
    math(EXPR portable_arglast "${portable_argc}-1")
    set(portable_args)
    foreach(portable_arg RANGE ${portable_arglast})
      string(JSON portable_value GET "${portable_manifest}" cases ${portable_case} argv ${portable_arg})
      string(REPLACE "@FIXTURE_DIR@" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures" portable_value "${portable_value}")
      list(APPEND portable_args "${portable_value}")
    endforeach()
    if(portable_validation MATCHES "^v2")
      add_test(NAME v04_portable_${portable_validation}_${portable_id}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${portable_ranks}
        ${MPIEXEC_PREFLAGS} $<TARGET_FILE:v04_portable_${portable_validation}> ${MPIEXEC_POSTFLAGS} ${portable_args})
    else()
      add_test(NAME v04_portable_${portable_validation}_${portable_id}
        COMMAND v04_portable_${portable_validation} ${portable_args})
    endif()
    string(REGEX REPLACE "^v2.*" "v2" portable_label "${portable_validation}")
    set_tests_properties(v04_portable_${portable_validation}_${portable_id} PROPERTIES
      TIMEOUT ${portable_timeout} PROCESSORS ${portable_ranks} LABELS "portable_${portable_label}")
  endforeach()
endforeach()

add_executable(v04_models_exchange_routing_test mpi/models_exchange_routing_test.cpp)
target_include_directories(v04_models_exchange_routing_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_exchange_routing_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(portable_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_models_exchange_routing_mpi_${portable_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${portable_ranks}
    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:v04_models_exchange_routing_test> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_models_exchange_routing_mpi_${portable_ranks} PROPERTIES TIMEOUT 20)
endforeach()
add_executable(v04_models_portable_composition_test mpi/models_portable_composition_test.cpp)
target_include_directories(v04_models_portable_composition_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_portable_composition_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(portable_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_models_portable_composition_mpi_${portable_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${portable_ranks}
    ${MPIEXEC_PREFLAGS} $<TARGET_FILE:v04_models_portable_composition_test> ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_models_portable_composition_mpi_${portable_ranks} PROPERTIES TIMEOUT 20)
endforeach()

if(HUNDUN_BUILD_PORTABLE_CANTERA OR HUNDUN_ENABLE_REACTING_CANTERA)
  if(NOT HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM)
    set(HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/gas.yaml")
  endif()
  if(NOT EXISTS "${HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM}")
    message(FATAL_ERROR "Portable Cantera tests require an explicit synthetic mechanism")
  endif()
  add_executable(v04_models_cantera_backend_test unit/models_cantera_backend_test.cpp)
  target_link_libraries(v04_models_cantera_backend_test PRIVATE
    hundun_v04_portable_cantera)
  target_include_directories(v04_models_cantera_backend_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  add_test(NAME v04_models_cantera_backend COMMAND v04_models_cantera_backend_test
    "${HUNDUN_PORTABLE_CANTERA_TEST_MECHANISM}" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/nasa.yaml")
  set_tests_properties(v04_models_cantera_backend PROPERTIES TIMEOUT 30)
  add_executable(v04_models_cantera_kerosene_test unit/models_cantera_kerosene_test.cpp)
  target_link_libraries(v04_models_cantera_kerosene_test PRIVATE hundun_v04_portable_cantera)
  add_test(NAME v04_models_cantera_kerosene COMMAND v04_models_cantera_kerosene_test
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/kerosene.yaml" "e9e7b828f2705f2948a6910b6e18949fd2757b8e33dc722a7f9fbfb97dd69597")
  set_tests_properties(v04_models_cantera_kerosene PROPERTIES TIMEOUT 30)
  add_test(NAME v04_kerosene_input COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/kerosene_input_test.py"
    "$<TARGET_FILE:v04_models_cantera_kerosene_test>"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/kerosene.yaml")
  set_tests_properties(v04_kerosene_input PROPERTIES TIMEOUT 30)
  add_executable(v04_models_cantera_pairs_test unit/models_cantera_pairs_test.cpp)
  target_link_libraries(v04_models_cantera_pairs_test PRIVATE hundun_v04_portable_cantera)
  add_test(NAME v04_models_cantera_pairs COMMAND v04_models_cantera_pairs_test
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-pairs/mechanism.yaml"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-pairs/points.dat")
  set_tests_properties(v04_models_cantera_pairs PROPERTIES TIMEOUT 30)
  add_executable(v04_models_cantera_refinement_test unit/models_cantera_refinement_test.cpp)
  target_link_libraries(v04_models_cantera_refinement_test PRIVATE hundun_v04_portable_cantera)
  add_test(NAME v04_models_cantera_refinement COMMAND v04_models_cantera_refinement_test
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-pairs/mechanism.yaml"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-pairs/reject.dat")
  set_tests_properties(v04_models_cantera_refinement PROPERTIES TIMEOUT 30)
  add_executable(v04_models_spray_film_cantera_test unit/models_spray_film_cantera_test.cpp)
  target_include_directories(v04_models_spray_film_cantera_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(v04_models_spray_film_cantera_test PRIVATE hundun_v04_portable_cantera)
  add_test(NAME v04_models_spray_film_cantera COMMAND v04_models_spray_film_cantera_test
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/film.yaml")
  set_tests_properties(v04_models_spray_film_cantera PROPERTIES TIMEOUT 15)
  add_executable(v04_models_orders_test unit/models_orders_test.cpp)
  target_link_libraries(v04_models_orders_test PRIVATE hundun_v04_portable_cantera)
  target_include_directories(v04_models_orders_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  add_test(NAME v04_models_orders COMMAND v04_models_orders_test
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/orders.yaml")
  set_tests_properties(v04_models_orders PROPERTIES TIMEOUT 30)
  add_test(NAME v04_orders_input COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/orders_input_test.py"
    $<TARGET_FILE:v04_models_orders_test>
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/orders.yaml")
  set_tests_properties(v04_orders_input PROPERTIES TIMEOUT 30)
endif()

add_executable(v04_models_combustion_test
  unit/models_combustion_test.cpp)
target_link_libraries(v04_models_combustion_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_combustion COMMAND v04_models_combustion_test)

foreach(portable_slice IN ITEMS esf esf_state esf_reaction esf_backend tcr)
  add_executable(v04_models_${portable_slice}_test unit/models_${portable_slice}_test.cpp)
  target_include_directories(v04_models_${portable_slice}_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(v04_models_${portable_slice}_test PRIVATE hundun_v04_test_core)
  add_test(NAME v04_models_${portable_slice} COMMAND v04_models_${portable_slice}_test)
  set_tests_properties(v04_models_${portable_slice} PROPERTIES TIMEOUT 15)
endforeach()

add_executable(v04_models_kerosene_test unit/models_kerosene_test.cpp)
target_include_directories(v04_models_kerosene_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_kerosene_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_kerosene COMMAND v04_models_kerosene_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/kerosene-rates.dat")
set_tests_properties(v04_models_kerosene PROPERTIES TIMEOUT 15)

add_executable(v04_models_esf_roundoff_test unit/models_esf_roundoff_test.cpp)
target_include_directories(v04_models_esf_roundoff_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_esf_roundoff_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_esf_roundoff COMMAND v04_models_esf_roundoff_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/esf-noise.dat")
set_tests_properties(v04_models_esf_roundoff PROPERTIES TIMEOUT 15)
add_test(NAME v04_models_esf_bound_roundoff COMMAND v04_models_esf_roundoff_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/esf-bound.dat" 0)
set_tests_properties(v04_models_esf_bound_roundoff PROPERTIES TIMEOUT 15)

add_executable(v04_models_exchange_batch_test unit/models_exchange_batch_test.cpp)
target_include_directories(v04_models_exchange_batch_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_exchange_batch_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_exchange_batch COMMAND v04_models_exchange_batch_test)
set_tests_properties(v04_models_exchange_batch PROPERTIES TIMEOUT 15)

add_executable(v04_models_combustion_allocation_test
  unit/models_combustion_allocation_test.cpp)
target_link_libraries(v04_models_combustion_allocation_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_combustion_allocation COMMAND v04_models_combustion_allocation_test)

add_executable(v04_models_combustion_common_source_test
  unit/models_combustion_common_source_test.cpp)
target_link_libraries(v04_models_combustion_common_source_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_combustion_common_source COMMAND v04_models_combustion_common_source_test)

add_executable(v04_models_spray_test
  unit/models_spray_test.cpp)
target_link_libraries(v04_models_spray_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_spray COMMAND v04_models_spray_test)

add_executable(v04_models_spray_parcel_test unit/models_spray_parcel_test.cpp)
target_include_directories(v04_models_spray_parcel_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_parcel_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_models_spray_parcel COMMAND v04_models_spray_parcel_test)

foreach(spray_slice IN ITEMS breakup mechanics source transfer events thick)
  add_executable(v04_models_spray_${spray_slice}_test
    unit/models_spray_${spray_slice}_test.cpp)
  target_include_directories(v04_models_spray_${spray_slice}_test PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(v04_models_spray_${spray_slice}_test PRIVATE
    hundun_v04_test_core)
  add_test(NAME v04_models_spray_${spray_slice}
    COMMAND v04_models_spray_${spray_slice}_test)
endforeach()

add_executable(v04_models_spray_sgs_test unit/models_spray_sgs_test.cpp)
target_include_directories(v04_models_spray_sgs_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_sgs_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_sgs COMMAND v04_models_spray_sgs_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/sgs-breakup.dat")
set_tests_properties(v04_models_spray_sgs PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_sgs_step_test unit/models_spray_sgs_step_test.cpp)
target_include_directories(v04_models_spray_sgs_step_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_sgs_step_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_sgs_step COMMAND v04_models_spray_sgs_step_test)
set_tests_properties(v04_models_spray_sgs_step PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_transaction_test mpi/models_spray_transaction_test.cpp)
target_link_libraries(v04_models_spray_transaction_test PRIVATE hundun_v04_test_core)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_models_spray_transaction_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${rank_count}
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_models_spray_transaction_test>"
      ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_models_spray_transaction_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} TIMEOUT 30)
endforeach()

add_executable(v04_models_spray_migration_test mpi/models_spray_migration_test.cpp)
target_link_libraries(v04_models_spray_migration_test PRIVATE hundun_v04_test_core)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_models_spray_migration_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${rank_count}
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_models_spray_migration_test>"
      ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_models_spray_migration_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} TIMEOUT 30)
endforeach()

add_executable(v04_mesh_ibm_quadratic_test
  unit/mesh_ibm_quadratic_test.cpp)
target_link_libraries(v04_mesh_ibm_quadratic_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_mesh_ibm_quadratic COMMAND v04_mesh_ibm_quadratic_test)

add_executable(v04_mesh_ibm_surface_test
  unit/mesh_ibm_surface_test.cpp)
target_link_libraries(v04_mesh_ibm_surface_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_mesh_ibm_surface COMMAND v04_mesh_ibm_surface_test)

add_executable(v04_mesh_ibm_order_test
  numerical/mesh_ibm_order_test.cpp)
target_link_libraries(v04_mesh_ibm_order_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_mesh_ibm_order COMMAND v04_mesh_ibm_order_test)

add_executable(v04_solver_low_mach_mms_test
  numerical/solver_low_mach_mms_test.cpp)
target_link_libraries(v04_solver_low_mach_mms_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_low_mach_mms
  COMMAND v04_solver_low_mach_mms_test)
set_tests_properties(v04_solver_low_mach_mms PROPERTIES TIMEOUT 120)

add_executable(v04_reaction_response_test numerical/reaction_response_test.cpp)
target_link_libraries(v04_reaction_response_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_reaction_response COMMAND v04_reaction_response_test)
set_tests_properties(v04_reaction_response PROPERTIES TIMEOUT 30)

add_executable(v04_solver_enthalpy_terms_test
  numerical/solver_enthalpy_terms_test.cpp)
target_link_libraries(v04_solver_enthalpy_terms_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_enthalpy_terms_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
add_test(NAME v04_solver_enthalpy_terms
  COMMAND v04_solver_enthalpy_terms_test)
set_tests_properties(v04_solver_enthalpy_terms PROPERTIES TIMEOUT 120)

add_executable(v04_solver_source_stage_test
  numerical/solver_source_stage_test.cpp)
target_link_libraries(v04_solver_source_stage_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_source_stage
  COMMAND v04_solver_source_stage_test)
set_tests_properties(v04_solver_source_stage PROPERTIES TIMEOUT 60)

add_executable(v04_solver_species_conservation_test
  numerical/solver_species_conservation_test.cpp)
target_link_libraries(v04_solver_species_conservation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_species_conservation
  COMMAND v04_solver_species_conservation_test)
set_tests_properties(v04_solver_species_conservation PROPERTIES TIMEOUT 120)
add_executable(v04_solver_mass_exchange_test numerical/solver_mass_exchange_test.cpp)
target_link_libraries(v04_solver_mass_exchange_test PRIVATE hundun_v04_test_core MPI::MPI_C)
add_test(NAME v04_solver_mass_exchange COMMAND v04_solver_mass_exchange_test)
set_tests_properties(v04_solver_mass_exchange PROPERTIES TIMEOUT 60)
add_executable(v04_composition_balance_mpi_test mpi/composition_balance_mpi_test.cpp)
target_link_libraries(v04_composition_balance_mpi_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_composition_balance_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_composition_balance_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_composition_balance_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 30 RUN_SERIAL TRUE)
endforeach()
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mixture_bound_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_solver_species_conservation_test>"
      --bound ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mixture_bound_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 60 RUN_SERIAL TRUE)
  add_test(NAME v04_iem_transport_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_species_conservation_test>"
            --iem-solve ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_iem_transport_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_frozen_transport_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_species_conservation_test>"
            --frozen-solve ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_frozen_transport_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_esf_enthalpy_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_solver_species_conservation_test>"
            --esf-h-solve ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_esf_enthalpy_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
endforeach()

add_executable(v04_solver_sampled_direction_test
  numerical/solver_sampled_direction_test.cpp)
target_link_libraries(v04_solver_sampled_direction_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
add_test(NAME v04_solver_sampled_direction COMMAND v04_solver_sampled_direction_test)
set_tests_properties(v04_solver_sampled_direction PROPERTIES TIMEOUT 60)

add_executable(v04_solver_pressure_storage_test
  numerical/solver_pressure_storage_test.cpp)
target_link_libraries(v04_solver_pressure_storage_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_pressure_storage
  COMMAND v04_solver_pressure_storage_test)
set_tests_properties(v04_solver_pressure_storage PROPERTIES TIMEOUT 120)

add_executable(v04_solver_closed_gauge_prepare_mpi_test
  mpi/solver_closed_gauge_prepare_mpi_test.cpp)
target_compile_definitions(v04_solver_closed_gauge_prepare_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_solver_closed_gauge_prepare_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_closed_gauge_prepare_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_closed_gauge_prepare_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_closed_gauge_prepare_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120)
endforeach()

add_executable(v04_solver_thermophysical_coupling_test
  numerical/solver_thermophysical_coupling_test.cpp)
target_link_libraries(v04_solver_thermophysical_coupling_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_thermophysical_coupling
  COMMAND v04_solver_thermophysical_coupling_test)
set_tests_properties(v04_solver_thermophysical_coupling PROPERTIES TIMEOUT 120)

add_executable(v04_solver_pressure_energy_schur_test
  numerical/solver_pressure_energy_schur_test.cpp)
target_link_libraries(v04_solver_pressure_energy_schur_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_pressure_energy_schur
  COMMAND v04_solver_pressure_energy_schur_test)
set_tests_properties(v04_solver_pressure_energy_schur PROPERTIES TIMEOUT 120)

add_executable(v04_solver_pressure_energy_globalization_test
  numerical/solver_pressure_energy_globalization_test.cpp)
target_link_libraries(v04_solver_pressure_energy_globalization_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_pressure_energy_globalization
  COMMAND v04_solver_pressure_energy_globalization_test)
set_tests_properties(v04_solver_pressure_energy_globalization PROPERTIES
  TIMEOUT 60)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_pressure_energy_globalization_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_pressure_energy_globalization_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_solver_pressure_energy_globalization_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 60)
endforeach()

add_executable(v04_solver_thermophysical_idp_test
  numerical/solver_thermophysical_idp_test.cpp)
target_compile_definitions(v04_solver_thermophysical_idp_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_solver_thermophysical_idp_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_thermophysical_idp
  COMMAND v04_solver_thermophysical_idp_test)
set_tests_properties(v04_solver_thermophysical_idp PROPERTIES TIMEOUT 120)

add_test(NAME v04_solver_thermophysical_idp_mpi_2
  COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "2"
          ${MPIEXEC_PREFLAGS}
          "$<TARGET_FILE:v04_solver_thermophysical_idp_test>"
          ${MPIEXEC_POSTFLAGS})
set_tests_properties(v04_solver_thermophysical_idp_mpi_2 PROPERTIES
  PROCESSORS 2
  TIMEOUT 120)

add_executable(v04_solver_thermophysical_ghost_authority_mpi_test
  mpi/solver_thermophysical_ghost_authority_mpi_test.cpp)
target_link_libraries(v04_solver_thermophysical_ghost_authority_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_thermophysical_ghost_authority_mpi_2
  COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "2"
          ${MPIEXEC_PREFLAGS}
          "$<TARGET_FILE:v04_solver_thermophysical_ghost_authority_mpi_test>"
          ${MPIEXEC_POSTFLAGS})
set_tests_properties(v04_solver_thermophysical_ghost_authority_mpi_2 PROPERTIES
  PROCESSORS 2
  TIMEOUT 120)

add_executable(v04_solver_piso_authority_test
  unit/solver_piso_authority_test.cpp)
target_link_libraries(v04_solver_piso_authority_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_piso_authority
  COMMAND v04_solver_piso_authority_test)
set_tests_properties(v04_solver_piso_authority PROPERTIES TIMEOUT 60)

add_executable(v04_solver_pressure_boundary_plan_test
  unit/solver_pressure_boundary_plan_test.cpp)
target_link_libraries(v04_solver_pressure_boundary_plan_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_pressure_boundary_plan
  COMMAND v04_solver_pressure_boundary_plan_test)
set_tests_properties(v04_solver_pressure_boundary_plan PROPERTIES TIMEOUT 60)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_pressure_boundary_plan_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_pressure_boundary_plan_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_pressure_boundary_plan_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120)
endforeach()

add_executable(v04_solver_initialization_projection_test
  unit/solver_initialization_projection_test.cpp)
target_link_libraries(v04_solver_initialization_projection_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_initialization_projection
  COMMAND v04_solver_initialization_projection_test)
set_tests_properties(v04_solver_initialization_projection PROPERTIES
  TIMEOUT 120)

add_executable(v04_solver_initialization_projection_mpi_test
  mpi/solver_initialization_projection_mpi_test.cpp)
target_link_libraries(v04_solver_initialization_projection_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_initialization_projection_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_initialization_projection_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_initialization_projection_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120)
endforeach()

add_executable(v04_solver_piso_mutation_test
  unit/solver_piso_mutation_test.cpp)
target_link_libraries(v04_solver_piso_mutation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_piso_mutation
  COMMAND v04_solver_piso_mutation_test)
set_tests_properties(v04_solver_piso_mutation PROPERTIES TIMEOUT 60)

add_executable(v04_solver_piso_checkerboard_test
  numerical/solver_piso_checkerboard_test.cpp)
target_link_libraries(v04_solver_piso_checkerboard_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_piso_checkerboard
  COMMAND v04_solver_piso_checkerboard_test)
set_tests_properties(v04_solver_piso_checkerboard PROPERTIES TIMEOUT 60)
foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_solver_piso_checkerboard_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
            ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:v04_solver_piso_checkerboard_test>
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_piso_checkerboard_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 60)
endforeach()

add_executable(v04_solver_piso_temporal_order_test
  numerical/solver_piso_temporal_order_test.cpp)
target_link_libraries(v04_solver_piso_temporal_order_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_piso_temporal_order
  COMMAND v04_solver_piso_temporal_order_test)
set_tests_properties(v04_solver_piso_temporal_order PROPERTIES TIMEOUT 60)

add_executable(v04_solver_ibm_pressure_operator_test
  unit/solver_ibm_pressure_operator_test.cpp)
target_link_libraries(v04_solver_ibm_pressure_operator_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_ibm_pressure_operator
  COMMAND v04_solver_ibm_pressure_operator_test)
set_tests_properties(v04_solver_ibm_pressure_operator PROPERTIES TIMEOUT 120)

add_executable(v04_solver_ibm_equation_interface_test
  unit/solver_ibm_equation_interface_test.cpp)
target_link_libraries(v04_solver_ibm_equation_interface_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_ibm_equation_interface
  COMMAND v04_solver_ibm_equation_interface_test)
set_tests_properties(v04_solver_ibm_equation_interface PROPERTIES TIMEOUT 120)

add_executable(v04_solver_ibm_scalar_mms_test numerical/solver_ibm_scalar_mms_test.cpp)
target_link_libraries(v04_solver_ibm_scalar_mms_test PRIVATE hundun_v04_test_core MPI::MPI_C)
add_test(NAME v04_solver_ibm_scalar_mms COMMAND v04_solver_ibm_scalar_mms_test)
set_tests_properties(v04_solver_ibm_scalar_mms PROPERTIES TIMEOUT 600 LABELS "v04_focused;scalar-conservation")

add_executable(v04_solver_ibm_force_oracle_test
  numerical/solver_ibm_force_oracle_test.cpp)
target_link_libraries(v04_solver_ibm_force_oracle_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_ibm_force_oracle
  COMMAND v04_solver_ibm_force_oracle_test)
set_tests_properties(v04_solver_ibm_force_oracle PROPERTIES TIMEOUT 120)

add_executable(v04_solver_ibm_force_mutation_test
  numerical/solver_ibm_force_mutation_test.cpp)
target_link_libraries(v04_solver_ibm_force_mutation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_ibm_force_mutation
  COMMAND v04_solver_ibm_force_mutation_test)
set_tests_properties(v04_solver_ibm_force_mutation PROPERTIES TIMEOUT 120)

add_executable(v04_solver_equations_mpi_test
  mpi/solver_equations_mpi_test.cpp)
target_link_libraries(v04_solver_equations_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_equations_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_equations_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_equations_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_solver_piso_mpi_test
  mpi/solver_piso_mpi_test.cpp)
target_include_directories(v04_solver_piso_mpi_test PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/../src)
target_compile_definitions(v04_solver_piso_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_solver_piso_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_piso_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_piso_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_piso_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 180)
endforeach()

add_executable(v04_solver_ibm_physical_boundary_flux_mpi_test
  mpi/solver_ibm_physical_boundary_flux_mpi_test.cpp)
target_include_directories(v04_solver_ibm_physical_boundary_flux_mpi_test PRIVATE
  ${CMAKE_CURRENT_SOURCE_DIR}/../src)
target_compile_definitions(v04_solver_ibm_physical_boundary_flux_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_solver_ibm_physical_boundary_flux_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_ibm_physical_boundary_flux_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_ibm_physical_boundary_flux_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_solver_ibm_physical_boundary_flux_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 180)
endforeach()

add_executable(v04_solver_ibm_force_mpi_test
  mpi/solver_ibm_force_mpi_test.cpp)
target_link_libraries(v04_solver_ibm_force_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_ibm_force_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_ibm_force_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_ibm_force_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 180)
endforeach()

add_executable(v04_mesh_ibm_stencil_mpi_test
  mpi/mesh_ibm_stencil_mpi_test.cpp)
target_link_libraries(v04_mesh_ibm_stencil_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mesh_ibm_stencil_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_mesh_ibm_stencil_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mesh_ibm_stencil_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_mesh_ibm_import_mpi_test
  mpi/mesh_ibm_import_mpi_test.cpp)
target_link_libraries(v04_mesh_ibm_import_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mesh_ibm_import_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_mesh_ibm_import_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mesh_ibm_import_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_mesh_ibm_plan_test
  integration/mesh_ibm_plan_test.cpp)
target_link_libraries(v04_mesh_ibm_plan_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mesh_ibm_plan_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_mesh_ibm_plan_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mesh_ibm_plan_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_core_execution_graph_test
  unit/core_execution_graph_test.cpp)
target_link_libraries(v04_core_execution_graph_test PRIVATE hundun_v04_test_core)
target_compile_definitions(v04_core_execution_graph_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_core_execution_graph COMMAND v04_core_execution_graph_test)

add_executable(v04_core_product_freeze_test
  integration/core_product_freeze_test.cpp)
target_link_libraries(v04_core_product_freeze_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_core_product_freeze_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_core_product_freeze_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_core_product_freeze COMMAND v04_core_product_freeze_test)
set_tests_properties(v04_core_product_freeze PROPERTIES TIMEOUT 120)

add_executable(v04_core_hot_resource_test
  integration/core_hot_resource_test.cpp)
target_link_libraries(v04_core_hot_resource_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_compile_definitions(v04_core_hot_resource_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
add_test(NAME v04_core_hot_resource COMMAND v04_core_hot_resource_test)
set_tests_properties(v04_core_hot_resource PROPERTIES TIMEOUT 120)

add_executable(v04_core_product_freeze_mpi_test
  mpi/core_product_freeze_mpi_test.cpp)
target_link_libraries(v04_core_product_freeze_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_core_product_freeze_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_core_product_freeze_mpi_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_core_product_freeze_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_core_product_freeze_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 180)
  add_test(NAME v04_scalar_catalog_order_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--scalar-catalog-order-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_scalar_catalog_order_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 60)
  add_test(NAME v04_core_temporal_guard_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--temporal-guard-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_core_temporal_guard_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
  add_test(NAME v04_core_candidate_globalization_red_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--candidate-globalization-red-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_candidate_globalization_red_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
  add_test(NAME v04_core_multispecies_open_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--multispecies-open-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_multispecies_open_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 180)
  add_test(NAME v04_core_fresh_open_eos_flux_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--fresh-open-eos-flux-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_fresh_open_eos_flux_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
  add_test(NAME v04_core_open_periodic_target_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--open-linear-target-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_core_open_periodic_target_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 120)
  add_test(NAME v04_core_fresh_initialize_contract_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--fresh-initialize-contract-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_fresh_initialize_contract_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
  add_test(NAME v04_core_restart_allocation_contract_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--restart-allocation-contract-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_restart_allocation_contract_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
  add_test(NAME v04_core_unsupported_boundary_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--unsupported-boundary-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_unsupported_boundary_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_core_product_localized_immersed_compile_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--localized-immersed-compile-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_product_localized_immersed_compile_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 60)
  add_test(
    NAME v04_core_product_localized_immersed_bind_fail_close_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_product_freeze_mpi_test>"
            "--localized-immersed-bind-fail-close-only"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(
    v04_core_product_localized_immersed_bind_fail_close_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 60)
endforeach()

add_executable(v04_io_restart_mpi_test
  mpi/io_restart_mpi_test.cpp)
target_link_libraries(v04_io_restart_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_io_restart_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_io_restart_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_io_restart_mpi_4
  COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "4"
          ${MPIEXEC_PREFLAGS}
          "$<TARGET_FILE:v04_io_restart_mpi_test>"
          ${MPIEXEC_POSTFLAGS})
set_tests_properties(v04_io_restart_mpi_4 PROPERTIES
  PROCESSORS 4
  TIMEOUT 180)

add_library(v04_checkpoint_allocation_probe SHARED
  support/checkpoint_allocation_probe.cpp)
target_link_libraries(v04_checkpoint_allocation_probe PRIVATE MPI::MPI_C)
target_compile_features(v04_checkpoint_allocation_probe PRIVATE cxx_std_17)
target_compile_definitions(v04_checkpoint_allocation_probe PRIVATE
  OMPI_SKIP_MPICXX=1 MPICH_SKIP_MPICXX=1)

add_executable(v04_io_product_path_test
  integration/io_product_path_test.cpp)
target_link_libraries(v04_io_product_path_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_io_product_path COMMAND v04_io_product_path_test)
set_tests_properties(v04_io_product_path PROPERTIES TIMEOUT 120)
foreach(rank_count IN ITEMS 1 2 4)
  foreach(output_kind IN ITEMS visit evidence screen monitor)
    add_test(NAME v04_io_${output_kind}_syscalls_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
              ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_io_product_path_test>"
              "${output_kind}-syscalls" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_io_${output_kind}_syscalls_mpi_${rank_count}
      PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 45)
  endforeach()
endforeach()
foreach(rank_count IN ITEMS 2 4)
  foreach(output_kind IN ITEMS visit evidence screen monitor)
    add_test(NAME v04_io_${output_kind}_allocation_failure_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
              ${MPIEXEC_PREFLAGS}
              "$<TARGET_FILE:v04_io_product_path_test>" "${output_kind}"
              ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_io_${output_kind}_allocation_failure_mpi_${rank_count}
      PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 45)
  endforeach()
endforeach()

add_executable(v04_solver_mass_balanced_outlet_mpi_test
  mpi/solver_mass_balanced_outlet_mpi_test.cpp)
target_link_libraries(v04_solver_mass_balanced_outlet_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_mass_balanced_outlet_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      $<TARGET_FILE:v04_solver_mass_balanced_outlet_mpi_test>)
  set_tests_properties(v04_solver_mass_balanced_outlet_mpi_${rank_count}
    PROPERTIES TIMEOUT 120)
endforeach()

add_executable(v04_solver_scalar_mass_remap_mpi_test
  mpi/solver_scalar_mass_remap_mpi_test.cpp)
target_compile_definitions(v04_solver_scalar_mass_remap_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_solver_scalar_mass_remap_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_scalar_mass_remap_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      $<TARGET_FILE:v04_solver_scalar_mass_remap_mpi_test>)
  set_tests_properties(v04_solver_scalar_mass_remap_mpi_${rank_count}
    PROPERTIES TIMEOUT 120)
endforeach()

add_executable(v04_app_init_case_test
  integration/app_init_case_test.cpp)
target_link_libraries(v04_app_init_case_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_compile_definitions(v04_app_init_case_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
add_test(NAME v04_app_init_case COMMAND v04_app_init_case_test)
set_tests_properties(v04_app_init_case PROPERTIES TIMEOUT 120)

set(hundun_algorithm_cli_options)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  list(APPEND hundun_algorithm_cli_options --cantera)
endif()
add_test(NAME v04_app_algorithm_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/app_algorithm_cli_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py"
    ${hundun_algorithm_cli_options})
set_tests_properties(v04_app_algorithm_cli PROPERTIES PROCESSORS 4 TIMEOUT 120)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_executable(v04_chemistry_restart_test integration/chemistry_restart_test.cpp)
  target_link_libraries(v04_chemistry_restart_test PRIVATE hundun_v04_core MPI::MPI_C)
  add_test(NAME v04_chemistry_restart COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/chemistry_restart_test.py"
    "$<TARGET_FILE:hundun>" "$<TARGET_FILE:v04_chemistry_restart_test>" "${MPIEXEC_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py")
  set_tests_properties(v04_chemistry_restart PROPERTIES PROCESSORS 4 TIMEOUT 120)
  add_test(NAME v04_species_terminal_refinement COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/species_terminal_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py")
  set_tests_properties(v04_species_terminal_refinement PROPERTIES PROCESSORS 4 TIMEOUT 120)
  add_executable(v04_kerosene_transport_test integration/kerosene_transport_test.cpp)
  target_link_libraries(v04_kerosene_transport_test PRIVATE hundun_v04_core MPI::MPI_C)
  foreach(hundun_ker_ranks IN ITEMS 1 2 4)
    add_test(NAME v04_kerosene_transport_mpi_${hundun_ker_ranks}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${hundun_ker_ranks}"
      "$<TARGET_FILE:v04_kerosene_transport_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow/viscosity.dat")
    set_tests_properties(v04_kerosene_transport_mpi_${hundun_ker_ranks}
      PROPERTIES PROCESSORS ${hundun_ker_ranks} TIMEOUT 60)
  endforeach()
  add_test(NAME v04_kerosene_flow COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/kerosene_flow_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py")
  set_tests_properties(v04_kerosene_flow PROPERTIES PROCESSORS 4 TIMEOUT 120)
  add_executable(v04_kerosene_esf_test integration/kerosene_esf_test.cpp)
  target_link_libraries(v04_kerosene_esf_test PRIVATE hundun_v04_core MPI::MPI_C)
  add_test(NAME v04_pdf_pressure_import_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/pdf_pressure_test.py"
      "$<TARGET_FILE:v04_pdf_import>" "$<TARGET_FILE:hundun>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/ip")
  set_tests_properties(v04_pdf_pressure_import_cli PROPERTIES TIMEOUT 120 PROCESSORS 4 RUN_SERIAL TRUE)
  add_executable(v04_esf_output_test integration/esf_output_test.cpp)
  target_link_libraries(v04_esf_output_test PRIVATE hundun_v04_core MPI::MPI_C)
  add_test(NAME v04_esf_output_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/esf_output_test.py"
      "$<TARGET_FILE:hundun>" "$<TARGET_FILE:v04_esf_output_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow" "${MPIEXEC_EXECUTABLE}"
      "${CMAKE_CURRENT_BINARY_DIR}/eo")
  set_tests_properties(v04_esf_output_cli PROPERTIES TIMEOUT 120 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_kerosene_esf COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/kerosene_esf_test.py"
    "$<TARGET_FILE:hundun>" "$<TARGET_FILE:v04_kerosene_esf_test>" "${MPIEXEC_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py")
  set_tests_properties(v04_kerosene_esf PROPERTIES PROCESSORS 4 TIMEOUT 120
    ENVIRONMENT "HF_P1_TEST=1;HF_P2_CARRIER=1")
  foreach(esf_fields IN ITEMS 8 16)
    add_test(NAME v04_kerosene_esf_${esf_fields} COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/kerosene_esf_test.py"
      "$<TARGET_FILE:hundun>" "$<TARGET_FILE:v04_kerosene_esf_test>" "${MPIEXEC_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/../../../tools/v04_evidence_validate.py" "${esf_fields}")
    set_tests_properties(v04_kerosene_esf_${esf_fields} PROPERTIES PROCESSORS 4 TIMEOUT 240
      ENVIRONMENT "HF_P1_TEST=1;HF_P2_CARRIER=1")
  endforeach()
endif()

add_executable(v04_app_driver_test
  integration/app_driver_test.cpp)
target_link_libraries(v04_app_driver_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_app_driver_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_app_driver_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_app_driver COMMAND v04_app_driver_test)
set_tests_properties(v04_app_driver PROPERTIES TIMEOUT 120)

add_executable(v04_full_half_restart_compare
  integration/full_half_restart_compare.cpp)
target_link_libraries(v04_full_half_restart_compare PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_compile_definitions(v04_full_half_restart_compare PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
add_test(NAME v04_full_half_restart_compare_selftest
  COMMAND v04_full_half_restart_compare --self-test)
set_tests_properties(v04_full_half_restart_compare_selftest
  PROPERTIES TIMEOUT 180)

add_test(NAME v04_restart_rank_change_continue
  COMMAND "${CMAKE_COMMAND}"
          "-DPRODUCT=$<TARGET_FILE:hundun>"
          "-DCOMPARATOR=$<TARGET_FILE:v04_full_half_restart_compare>"
          "-DPYTHON=${HUNDUN_V04_PYTHON_EXECUTABLE}"
          "-DVALIDATOR=${hundun_repository_root}/tools/v04_evidence_validate.py"
          "-DPROBE_ROOT=${CMAKE_CURRENT_BINARY_DIR}/v04-restart-rank-change"
          "-DSOURCE_ROOT=${CMAKE_CURRENT_SOURCE_DIR}/.."
          "-DMPIEXEC_EXECUTABLE=${MPIEXEC_EXECUTABLE}"
          "-DMPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
          "-DMPIEXEC_PREFLAGS=${MPIEXEC_PREFLAGS}"
          "-DMPIEXEC_POSTFLAGS=${MPIEXEC_POSTFLAGS}"
          -P "${CMAKE_CURRENT_SOURCE_DIR}/integration/restart_rank_change_continue_test.cmake")
set_tests_properties(v04_restart_rank_change_continue PROPERTIES
  PROCESSORS 4
  TIMEOUT 300)

add_executable(v04_product_fresh_projection_test
  integration/product_fresh_projection_test.cpp)
target_link_libraries(v04_product_fresh_projection_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_product_fresh_projection_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_product_fresh_projection_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_product_fresh_projection
  COMMAND v04_product_fresh_projection_test)
set_tests_properties(v04_product_fresh_projection PROPERTIES TIMEOUT 180)

add_executable(v04_product_fresh_projection_mpi_test
  mpi/product_fresh_projection_mpi_test.cpp)
target_link_libraries(v04_product_fresh_projection_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_product_fresh_projection_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_product_fresh_projection_mpi_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_fresh_projection_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_product_fresh_projection_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_fresh_projection_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 180)
endforeach()

add_executable(v04_product_pressure_energy_retry_mpi_test
  mpi/product_pressure_energy_retry_mpi_test.cpp)
target_link_libraries(v04_product_pressure_energy_retry_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_product_pressure_energy_retry_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_product_pressure_energy_retry_mpi_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/.."
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_pressure_energy_retry_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_product_pressure_energy_retry_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_pressure_energy_retry_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 180)
  add_test(NAME v04_attempt_progress_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_product_pressure_energy_retry_mpi_test>"
            --attempt-progress ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_attempt_progress_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_product_generic_thermal_halo_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_product_pressure_energy_retry_mpi_test>"
            --generic-thermal-halo ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_generic_thermal_halo_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 180)
endforeach()

add_executable(v04_product_cn_time_test integration/product_cn_time_test.cpp)
target_link_libraries(v04_product_cn_time_test PRIVATE hundun_v04_test_core MPI::MPI_C)
add_test(NAME v04_product_cn_time COMMAND v04_product_cn_time_test)
add_test(NAME v04_product_be_shear_time COMMAND v04_product_cn_time_test --be)
add_test(NAME v04_product_cn_heat_time COMMAND v04_product_cn_time_test --heat)
set_tests_properties(v04_product_cn_heat_time PROPERTIES TIMEOUT 120)
set_tests_properties(v04_product_cn_time v04_product_be_shear_time PROPERTIES TIMEOUT 120)

add_executable(v04_product_pressure_energy_temporal_convergence_test
  integration/product_pressure_energy_temporal_convergence_test.cpp)
target_link_libraries(v04_product_pressure_energy_temporal_convergence_test
  PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_product_pressure_energy_temporal_convergence
  COMMAND v04_product_pressure_energy_temporal_convergence_test)
set_tests_properties(v04_product_pressure_energy_temporal_convergence
  PROPERTIES TIMEOUT 180)
add_test(NAME v04_product_simple_pressure_energy_temporal_convergence
  COMMAND v04_product_pressure_energy_temporal_convergence_test --simple)
set_tests_properties(v04_product_simple_pressure_energy_temporal_convergence
  PROPERTIES TIMEOUT 180)
add_test(NAME v04_product_restart_method_history
  COMMAND v04_product_pressure_energy_temporal_convergence_test --method-recovery)
set_tests_properties(v04_product_restart_method_history PROPERTIES TIMEOUT 45)
add_test(NAME v04_product_scalar_splitting_observation
  COMMAND v04_product_pressure_energy_temporal_convergence_test --scalar-splitting)
set_tests_properties(v04_product_scalar_splitting_observation
  PROPERTIES TIMEOUT 180 LABELS "v04_method_observation")

add_executable(v04_product_method_direction_probe
  mpi/product_method_direction_probe.cpp)
target_link_libraries(v04_product_method_direction_probe PRIVATE
  hundun_v04_test_core MPI::MPI_C)
target_include_directories(v04_product_method_direction_probe PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_product_method_direction_probe PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)

add_executable(v04_core_resource_contract_test
  unit/core_resource_contract_test.cpp)
target_link_libraries(v04_core_resource_contract_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_core_resource_contract COMMAND v04_core_resource_contract_test)

add_executable(v04_solver_linear_lifecycle_test
  unit/solver_linear_lifecycle_test.cpp)
target_link_libraries(v04_solver_linear_lifecycle_test PRIVATE
  hundun_v04_test_core)
add_test(NAME v04_solver_linear_lifecycle
  COMMAND v04_solver_linear_lifecycle_test)

add_executable(v04_solver_mg_reuse_test
  unit/solver_mg_reuse_test.cpp)
target_link_libraries(v04_solver_mg_reuse_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_mg_reuse_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_mg_reuse_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_solver_mg_reuse COMMAND v04_solver_mg_reuse_test)

add_executable(v04_solver_mg_chebyshev_test
  unit/solver_mg_chebyshev_test.cpp)
target_link_libraries(v04_solver_mg_chebyshev_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_mg_chebyshev_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_mg_chebyshev_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_solver_mg_chebyshev COMMAND v04_solver_mg_chebyshev_test)

add_executable(v04_solver_mg_convergence_test
  numerical/solver_mg_convergence_test.cpp)
target_link_libraries(v04_solver_mg_convergence_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_mg_convergence
  COMMAND v04_solver_mg_convergence_test)
set_tests_properties(v04_solver_mg_convergence PROPERTIES TIMEOUT 120)

add_executable(v04_solver_mg_coarse_use_test
  numerical/solver_mg_coarse_use_test.cpp)
target_link_libraries(v04_solver_mg_coarse_use_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_mg_coarse_use
  COMMAND v04_solver_mg_coarse_use_test)
set_tests_properties(v04_solver_mg_coarse_use PROPERTIES TIMEOUT 120)

add_executable(v04_solver_mg_line_relaxation_test
  numerical/solver_mg_line_relaxation_test.cpp)
target_link_libraries(v04_solver_mg_line_relaxation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_mg_line_relaxation_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_mg_line_relaxation_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_solver_mg_line_relaxation
  COMMAND v04_solver_mg_line_relaxation_test)
set_tests_properties(v04_solver_mg_line_relaxation PROPERTIES TIMEOUT 120)

add_executable(v04_solver_mg_krylov_isolation_test
  integration/solver_mg_krylov_isolation_test.cpp)
target_link_libraries(v04_solver_mg_krylov_isolation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_mg_krylov_isolation
  COMMAND v04_solver_mg_krylov_isolation_test)

add_executable(v04_solver_krylov_basis_update_test
  unit/solver_krylov_basis_update_test.cpp)
target_link_libraries(v04_solver_krylov_basis_update_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_krylov_basis_update_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_krylov_basis_update_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
add_test(NAME v04_solver_krylov_basis_update
  COMMAND v04_solver_krylov_basis_update_test)

add_executable(v04_solver_hypre_isolation_test
  integration/solver_hypre_isolation_test.cpp)
target_link_libraries(v04_solver_hypre_isolation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_hypre_isolation_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_hypre_isolation_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
if(HUNDUN_ENABLE_HYPRE)
  target_compile_definitions(v04_solver_hypre_isolation_test PRIVATE
    HUNDUN_V04_TEST_HAVE_HYPRE=1)
  target_link_libraries(v04_solver_hypre_isolation_test PRIVATE HYPRE::HYPRE)
endif()
add_test(NAME v04_solver_hypre_isolation
  COMMAND v04_solver_hypre_isolation_test)
foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_solver_hypre_communicator_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_hypre_isolation_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_hypre_communicator_mpi_${rank_count}
    PROPERTIES
      PROCESSORS "${rank_count}"
      TIMEOUT 60)
endforeach()

add_executable(v04_solver_mg_mpi_test
  mpi/solver_mg_mpi_test.cpp)
target_link_libraries(v04_solver_mg_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_mg_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_mg_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_mg_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_mg_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_mg_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_solver_mg_update_contract_mpi_test
  mpi/solver_mg_update_contract_mpi_test.cpp)
target_link_libraries(v04_solver_mg_update_contract_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_mg_update_contract_mpi_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_mg_update_contract_mpi_test PRIVATE HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_solver_mg_update_contract_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_mg_update_contract_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_mg_update_contract_mpi_${rank_count}
    PROPERTIES
      PROCESSORS "${rank_count}"
      TIMEOUT 60)
endforeach()

add_executable(v04_solver_mg_odd_partition_mpi_test
  mpi/solver_mg_odd_partition_mpi_test.cpp)
target_link_libraries(v04_solver_mg_odd_partition_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_solver_mg_odd_partition_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_mg_odd_partition_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_mg_odd_partition_mpi_${rank_count}
    PROPERTIES
      PROCESSORS "${rank_count}"
      TIMEOUT 120)
endforeach()

add_executable(v04_solver_krylov_mpi_test
  mpi/solver_krylov_mpi_test.cpp)
target_link_libraries(v04_solver_krylov_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_solver_krylov_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_solver_krylov_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)

add_executable(v04_solver_reduction_mpi_test
  mpi/solver_reduction_mpi_test.cpp)
target_link_libraries(v04_solver_reduction_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_krylov_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_krylov_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_krylov_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 90)

  add_test(NAME v04_solver_reduction_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_reduction_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_reduction_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 60)
endforeach()

add_executable(v04_physics_thermo_test
  unit/physics_thermo_test.cpp)
target_link_libraries(v04_physics_thermo_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_physics_thermo COMMAND v04_physics_thermo_test)

add_executable(v04_app_failure_report_test unit/app_failure_report_test.cpp)
target_link_libraries(v04_app_failure_report_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_app_failure_report COMMAND v04_app_failure_report_test)
add_test(NAME v04_thermo_failure_cli_mpi_2
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/integration/thermo_failure_cli_test.py"
    --runner "$<TARGET_FILE:v04_thin_domain_runner>" --app "$<TARGET_FILE:hundun>"
    --seed "$<TARGET_FILE:v04_product_ibm_placeholder_test>"
    --mpi "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_thermo_failure_cli_mpi_2 PROPERTIES TIMEOUT 190 PROCESSORS 2)

add_executable(v04_product_ibm_placeholder_test mpi/product_ibm_placeholder_mpi_test.cpp)
target_link_libraries(v04_product_ibm_placeholder_test PRIVATE hundun_v04_test_core)
target_compile_definitions(v04_product_ibm_placeholder_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
foreach(ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_ibm_placeholder_mpi_${ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" ${ranks}
      "$<TARGET_FILE:v04_product_ibm_placeholder_test>")
  set_tests_properties(v04_product_ibm_placeholder_mpi_${ranks}
    PROPERTIES RUN_SERIAL TRUE PROCESSORS ${ranks} TIMEOUT 120)
endforeach()

add_executable(v04_physics_thermophysical_compiler_test
  mpi/physics_thermophysical_compiler_test.cpp)
target_include_directories(v04_physics_thermophysical_compiler_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_physics_thermophysical_compiler_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_physics_thermophysical_compiler_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_physics_thermophysical_compiler_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_physics_thermophysical_compiler_${rank_count}
    PROPERTIES
      PROCESSORS "${rank_count}"
      TIMEOUT 30)
endforeach()

add_executable(v04_physics_transport_test
  unit/physics_transport_test.cpp)
target_link_libraries(v04_physics_transport_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_physics_transport COMMAND v04_physics_transport_test)
set_tests_properties(v04_physics_transport PROPERTIES TIMEOUT 30)

add_executable(v04_physics_contribution_test
  unit/physics_contribution_test.cpp)
target_link_libraries(v04_physics_contribution_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_physics_contribution COMMAND v04_physics_contribution_test)

add_executable(v04_physics_wale_test
  unit/physics_wale_test.cpp)
target_link_libraries(v04_physics_wale_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_physics_wale COMMAND v04_physics_wale_test)

add_executable(v04_physics_vreman_test
  unit/physics_vreman_test.cpp)
target_link_libraries(v04_physics_vreman_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_physics_vreman COMMAND v04_physics_vreman_test)

add_executable(v04_physics_wall_function_test
  unit/physics_wall_function_test.cpp)
target_link_libraries(v04_physics_wall_function_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_physics_wall_function COMMAND v04_physics_wall_function_test)

add_executable(v04_physics_turbulence_mpi_test
  mpi/physics_turbulence_mpi_test.cpp)
target_link_libraries(v04_physics_turbulence_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_physics_turbulence_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_physics_turbulence_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_physics_turbulence_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 120)
endforeach()

add_executable(v04_solver_manufactured_cartesian_test
  numerical/solver_manufactured_cartesian_test.cpp)
target_link_libraries(v04_solver_manufactured_cartesian_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_manufactured_cartesian
  COMMAND v04_solver_manufactured_cartesian_test)
set_tests_properties(v04_solver_manufactured_cartesian PROPERTIES TIMEOUT 60)

add_executable(v04_solver_conservation_test
  numerical/solver_conservation_test.cpp)
target_link_libraries(v04_solver_conservation_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_solver_conservation COMMAND v04_solver_conservation_test)
set_tests_properties(v04_solver_conservation PROPERTIES TIMEOUT 60)

add_executable(v04_solver_decomposition_mpi_test
  mpi/solver_decomposition_mpi_test.cpp)
target_link_libraries(v04_solver_decomposition_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_solver_decomposition_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_solver_decomposition_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_solver_decomposition_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 60)
endforeach()

add_executable(v04_physics_closed_mass_test
  numerical/physics_closed_mass_test.cpp)
target_link_libraries(v04_physics_closed_mass_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_physics_closed_mass_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_physics_closed_mass_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_physics_closed_mass_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    TIMEOUT 30)
endforeach()

add_executable(v04_bc_compile_test
  unit/bc_compile_test.cpp)
target_link_libraries(v04_bc_compile_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_bc_compile COMMAND v04_bc_compile_test)

add_executable(v04_bc_apply_test
  unit/bc_apply_test.cpp)
target_link_libraries(v04_bc_apply_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_bc_apply COMMAND v04_bc_apply_test)

add_executable(v04_bc_thermo_test
  unit/bc_thermo_test.cpp)
target_link_libraries(v04_bc_thermo_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_bc_thermo COMMAND v04_bc_thermo_test)
add_test(NAME v04_bc_thermo_mpi_2
  COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "2"
          ${MPIEXEC_PREFLAGS}
          "$<TARGET_FILE:v04_bc_thermo_test>"
          ${MPIEXEC_POSTFLAGS})
set_tests_properties(v04_bc_thermo_mpi_2 PROPERTIES
  PROCESSORS 2
  TIMEOUT 60)

add_executable(v04_bc_nscbc_test
  unit/bc_nscbc_test.cpp)
target_link_libraries(v04_bc_nscbc_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_bc_nscbc COMMAND v04_bc_nscbc_test)

add_executable(v04_bc_time_test
  unit/bc_time_test.cpp)
target_link_libraries(v04_bc_time_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_bc_time_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_bc_time_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_bc_time_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_bc_decomposition_mpi_test
  mpi/bc_decomposition_mpi_test.cpp)
target_link_libraries(v04_bc_decomposition_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_bc_decomposition_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_bc_decomposition_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_bc_decomposition_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_parallel_cpu_test
  unit/parallel_cpu_test.cpp)
target_link_libraries(v04_parallel_cpu_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_parallel_cpu_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_parallel_cpu_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_parallel_cpu_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_core_arena_test
  unit/core_arena_test.cpp)
target_link_libraries(v04_core_arena_test PRIVATE hundun_v04_test_core)

add_test(NAME v04_core_arena COMMAND v04_core_arena_test)

add_executable(v04_core_transaction_test
  unit/core_transaction_test.cpp)
target_compile_definitions(v04_core_transaction_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_core_transaction_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

add_test(NAME v04_core_transaction COMMAND v04_core_transaction_test)

add_executable(v04_core_transaction_mpi_test
  mpi/core_transaction_mpi_test.cpp)
target_compile_definitions(v04_core_transaction_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_core_transaction_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_core_transaction_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_core_transaction_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_core_transaction_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_mesh_cartesian_test
  unit/mesh_cartesian_test.cpp)
target_link_libraries(v04_mesh_cartesian_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_mesh_cartesian COMMAND v04_mesh_cartesian_test)

add_executable(v04_mesh_focus_test
  unit/mesh_focus_test.cpp)
target_link_libraries(v04_mesh_focus_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_mesh_focus COMMAND v04_mesh_focus_test)

add_executable(v04_mesh_stl_scan_test
  unit/mesh_stl_scan_test.cpp)
target_include_directories(v04_mesh_stl_scan_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_mesh_stl_scan_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_mesh_stl_scan_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
add_test(NAME v04_mesh_stl_scan COMMAND v04_mesh_stl_scan_test)
set_tests_properties(v04_mesh_stl_scan PROPERTIES
  ENVIRONMENT "HUNDUN_V04_TEST_DATA=${CMAKE_CURRENT_SOURCE_DIR}/data")

add_executable(v04_mesh_stl_scan_mpi_test
  mpi/mesh_stl_scan_mpi_test.cpp)
target_include_directories(v04_mesh_stl_scan_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_mesh_stl_scan_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_mesh_stl_scan_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mesh_stl_scan_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_mesh_stl_scan_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mesh_stl_scan_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}"
    ENVIRONMENT "HUNDUN_V04_TEST_DATA=${CMAKE_CURRENT_SOURCE_DIR}/data")
endforeach()

if(CMAKE_BUILD_TYPE STREQUAL "Release")
  add_executable(v04_mesh_stl_scan_release_test
    performance/mesh_stl_scan_release_test.cpp)
  target_include_directories(v04_mesh_stl_scan_release_test PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_compile_definitions(v04_mesh_stl_scan_release_test PRIVATE
    HUNDUN_V04_ENABLE_TEST_ACCESS=1)
  target_link_libraries(v04_mesh_stl_scan_release_test PRIVATE
    hundun_v04_test_core
    MPI::MPI_C)
  add_test(NAME v04_mesh_stl_scan_release
    COMMAND v04_mesh_stl_scan_release_test)
  set_tests_properties(v04_mesh_stl_scan_release PROPERTIES
    ENVIRONMENT "HUNDUN_V04_TEST_DATA=${CMAKE_CURRENT_SOURCE_DIR}/data"
    LABELS "release;performance"
    TIMEOUT 60)
endif()

add_executable(v04_mesh_decomposition_mpi_test
  mpi/mesh_decomposition_mpi_test.cpp)
target_link_libraries(v04_mesh_decomposition_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mesh_decomposition_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_mesh_decomposition_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_mesh_decomposition_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_core_patch_inlets_test unit/core_patch_inlets_test.cpp)
target_link_libraries(v04_core_patch_inlets_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_core_patch_inlets COMMAND v04_core_patch_inlets_test)
set_tests_properties(v04_core_patch_inlets PROPERTIES TIMEOUT 120)

add_executable(v04_app_case_test
  unit/app_case_test.cpp)
target_link_libraries(v04_app_case_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)
target_include_directories(v04_app_case_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_app_case_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)

add_test(NAME v04_app_case COMMAND v04_app_case_test)
set_tests_properties(v04_app_case PROPERTIES
  ENVIRONMENT "HUNDUN_V04_TEST_DATA=${CMAKE_CURRENT_SOURCE_DIR}/data")

add_executable(v04_app_case_broadcast_test
  mpi/app_case_broadcast_test.cpp)
target_include_directories(v04_app_case_broadcast_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_app_case_broadcast_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_app_case_broadcast_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_app_case_broadcast_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_app_case_broadcast_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_app_case_broadcast_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

add_executable(v04_app_case_allocation_mpi_test
  mpi/app_case_allocation_mpi_test.cpp)
target_link_libraries(v04_app_case_allocation_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_app_case_allocation_mpi_test PRIVATE
  HUNDUN_V04_TEST_DATA="${CMAKE_CURRENT_SOURCE_DIR}/data")
foreach(rank_count IN ITEMS 1 2)
  add_test(NAME v04_app_case_allocation_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_app_case_allocation_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_app_case_allocation_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 60)
endforeach()

add_executable(v04_product_adaptive_limits_mpi_test
  mpi/product_adaptive_limits_mpi_test.cpp)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_application_identity_no_allocation_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_app_case_allocation_mpi_test>"
            ${MPIEXEC_POSTFLAGS} --identity-only)
  set_tests_properties(v04_application_identity_no_allocation_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 45)
endforeach()
target_link_libraries(v04_product_adaptive_limits_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_adaptive_limits_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_product_adaptive_limits_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_adaptive_limits_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 60)
endforeach()

add_executable(v04_app_resource_lifecycle_mpi_test
  mpi/app_resource_lifecycle_mpi_test.cpp)
target_link_libraries(v04_app_resource_lifecycle_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_app_resource_lifecycle_mpi_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${hundun_repository_root}")
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_app_resource_lifecycle_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_app_resource_lifecycle_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_app_resource_lifecycle_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 180)
endforeach()

add_executable(v04_app_control_contract_mpi_test mpi/app_control_contract_mpi_test.cpp)
target_link_libraries(v04_app_control_contract_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_app_control_contract_mpi_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${hundun_repository_root}")
foreach(rank_count IN ITEMS 2 4)
  add_test(NAME v04_app_control_contract_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_app_control_contract_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_app_control_contract_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 60 RUN_SERIAL TRUE)
endforeach()

add_executable(v04_app_output_failure_mpi_test
  mpi/app_output_failure_mpi_test.cpp)
target_link_libraries(v04_app_output_failure_mpi_test PRIVATE
  hundun_v04_test_core MPI::MPI_C)
target_include_directories(v04_app_output_failure_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_app_output_failure_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1
  HUNDUN_V04_SOURCE_ROOT="${hundun_repository_root}")
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_app_output_failure_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_app_output_failure_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_app_output_failure_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}" TIMEOUT 180)
endforeach()

add_executable(v04_parallel_halo_mpi_test
  mpi/parallel_halo_mpi_test.cpp)
target_include_directories(v04_parallel_halo_mpi_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_parallel_halo_mpi_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_parallel_halo_mpi_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

add_executable(v04_parallel_halo_failure_test
  mpi/parallel_halo_failure_test.cpp)
target_include_directories(v04_parallel_halo_failure_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_definitions(v04_parallel_halo_failure_test PRIVATE
  HUNDUN_V04_ENABLE_TEST_ACCESS=1)
target_link_libraries(v04_parallel_halo_failure_test PRIVATE
  hundun_v04_test_core
  MPI::MPI_C)

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_parallel_halo_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_parallel_halo_mpi_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_parallel_halo_mpi_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")

  add_test(NAME v04_parallel_halo_failure_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS}
            "$<TARGET_FILE:v04_parallel_halo_failure_test>"
            ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_parallel_halo_failure_${rank_count} PROPERTIES
    PROCESSORS "${rank_count}")
endforeach()

# The release selector is data, not a regex assembled by the runner.  Validate
# every entry at configure time and attach one stable label for execution.
include("${CMAKE_CURRENT_LIST_DIR}/focused_manifest.cmake")
foreach(focused_test IN LISTS HUNDUN_V04_FOCUSED_TESTS)
  if(NOT TEST "${focused_test}")
    message(FATAL_ERROR
      "v0.4 focused manifest names an unregistered test: ${focused_test}")
  endif()
  set_property(TEST "${focused_test}" APPEND PROPERTY LABELS v04_focused)
endforeach()
foreach(sanitizer_test IN LISTS HUNDUN_V04_FOCUSED_SANITIZER_TESTS)
  if(NOT sanitizer_test IN_LIST HUNDUN_V04_FOCUSED_TESTS)
    message(FATAL_ERROR
      "v0.4 sanitizer test is absent from focused manifest: ${sanitizer_test}")
  endif()
endforeach()

add_executable(v04_product_spray_mpi_test mpi/product_spray_mpi_test.cpp)
target_link_libraries(v04_product_spray_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(spray_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_spray_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-mean")
  set_tests_properties(v04_product_spray_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_wall_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-wall")
  set_tests_properties(v04_product_spray_wall_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_ibm_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-ibm")
  set_tests_properties(v04_product_spray_ibm_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_esf_ibm_wale_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-esf-ibm-wale")
  set_tests_properties(v04_product_spray_esf_ibm_wale_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_smag_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/smag")
  set_tests_properties(v04_product_smag_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_esf_ibm_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-esf-ibm")
  set_tests_properties(v04_product_spray_esf_ibm_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_esf_wall_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-esf-wall")
  set_tests_properties(v04_product_spray_esf_wall_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_esf_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-esf")
  set_tests_properties(v04_product_spray_esf_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
  add_test(NAME v04_product_spray_esf_passive_mpi_${spray_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${spray_ranks}
      $<TARGET_FILE:v04_product_spray_mpi_test> "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-spray-esf-passive")
  set_tests_properties(v04_product_spray_esf_passive_mpi_${spray_ranks} PROPERTIES TIMEOUT 60 PROCESSORS ${spray_ranks})
endforeach()

add_executable(v04_product_reaction_mpi_test mpi/product_reaction_mpi_test.cpp)
target_link_libraries(v04_product_reaction_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
target_compile_definitions(v04_product_reaction_mpi_test PRIVATE HUNDUN_V04_ENABLE_TEST_ACCESS=1)
foreach(reaction_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_reaction_mpi_${reaction_ranks}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${reaction_ranks}
      $<TARGET_FILE:v04_product_reaction_mpi_test>)
  set_tests_properties(v04_product_reaction_mpi_${reaction_ranks} PROPERTIES TIMEOUT 30 PROCESSORS ${reaction_ranks})
endforeach()

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_reaction_case_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-isomer" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_reaction_case_mpi_${rank_count} PROPERTIES TIMEOUT 30 PROCESSORS ${rank_count})
endforeach()

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_pasr_case_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-pasr" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_pasr_case_mpi_${rank_count} PROPERTIES TIMEOUT 30 PROCESSORS ${rank_count})
endforeach()

if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_executable(v04_esf_seed_test mpi/esf_seed_test.cpp)
  target_link_libraries(v04_esf_seed_test PRIVATE hundun_v04_core MPI::MPI_C)
  foreach(rank_count IN ITEMS 1 2 4)
    add_test(NAME v04_esf_seed_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        "$<TARGET_FILE:v04_esf_seed_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-cantera-esf")
    set_tests_properties(v04_esf_seed_mpi_${rank_count}
      PROPERTIES TIMEOUT 120 PROCESSORS ${rank_count} RUN_SERIAL TRUE)
  endforeach()
  add_executable(v04_esf_cn_test mpi/esf_cn_test.cpp)
  target_link_libraries(v04_esf_cn_test PRIVATE hundun_v04_test_core MPI::MPI_C)
  target_compile_definitions(v04_esf_cn_test PRIVATE HUNDUN_V04_ENABLE_TEST_ACCESS)
  foreach(rank_count IN ITEMS 1 2 4)
    add_test(NAME v04_esf_cn_heat_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        "$<TARGET_FILE:v04_esf_cn_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-cantera-esf")
    set_tests_properties(v04_esf_cn_heat_mpi_${rank_count}
      PROPERTIES ENVIRONMENT "HF_P1_TEST=1" TIMEOUT 120 PROCESSORS ${rank_count} RUN_SERIAL TRUE)
    add_test(NAME v04_pasr_cn_restart_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        "$<TARGET_FILE:v04_esf_cn_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-cantera-esf" "--pasr")
    set_tests_properties(v04_pasr_cn_restart_mpi_${rank_count}
      PROPERTIES TIMEOUT 120 PROCESSORS ${rank_count} RUN_SERIAL TRUE)
  endforeach()
  foreach(rank_count IN ITEMS 1 2 4)
    add_test(NAME v04_product_cantera_case_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-cantera-isomer" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_product_cantera_case_mpi_${rank_count} PROPERTIES TIMEOUT 30 PROCESSORS ${rank_count})
  endforeach()
endif()

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_product_esf_case_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-esf" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_product_esf_case_mpi_${rank_count} PROPERTIES TIMEOUT 60 PROCESSORS ${rank_count})
endforeach()

foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_restart_capacity_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-esf" --restart-capacity
      ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_esf_restart_capacity_mpi_${rank_count}
    PROPERTIES TIMEOUT 120 PROCESSORS ${rank_count} RUN_SERIAL TRUE)
endforeach()

foreach(tcr_mode IN ITEMS shadow experimental)
  foreach(rank_count IN ITEMS 1 2 4)
    add_test(NAME v04_product_tcr_${tcr_mode}_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-tcr-${tcr_mode}" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_product_tcr_${tcr_mode}_mpi_${rank_count} PROPERTIES TIMEOUT 60 PROCESSORS ${rank_count})
  endforeach()
endforeach()

if(HUNDUN_ENABLE_REACTING_CANTERA)
  foreach(rank_count IN ITEMS 1 2 4)
    add_test(NAME v04_product_cantera_esf_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_product_reaction_mpi_test>"
        "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/reacting-cantera-esf" ${MPIEXEC_POSTFLAGS})
    set_tests_properties(v04_product_cantera_esf_mpi_${rank_count} PROPERTIES TIMEOUT 60 PROCESSORS ${rank_count})
  endforeach()
endif()

set(coupled_cli_cases smag reacting-esf-ibm reacting-spray-esf-ibm reacting-spray-esf-wall reacting-spray-esf-outlet reacting-spray-ibm reacting-spray-outlet reacting-spray-wall reacting-esf reacting-tcr-experimental reacting-spray-mean reacting-spray-esf reacting-spray-esf-passive)
if(HUNDUN_ENABLE_REACTING_CANTERA)
  list(APPEND coupled_cli_cases esf-cn reacting-cantera-esf reacting-spray-esf-cantera reacting-spray-esf-ibm-cantera)
  add_test(NAME v04_spray_thick_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-cli"
      "${hundun_repository_root}/tools/v04_evidence_validate.py")
  set_tests_properties(v04_spray_thick_cli PROPERTIES TIMEOUT 90 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_cn_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-cn"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be)
  set_tests_properties(v04_spray_thick_cn_cli PROPERTIES TIMEOUT 180 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_esf_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-esf"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_thick_esf_cli PROPERTIES TIMEOUT 180 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_ibm_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-ibm"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf_ibm
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_thick_ibm_cli PROPERTIES TIMEOUT 240 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_sgs_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-sgs"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf_ibm_sgs
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_thick_sgs_cli PROPERTIES TIMEOUT 240 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_breakup_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-break"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf_ibm_breakup
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_thick_breakup_cli PROPERTIES TIMEOUT 240 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_tcr_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick-tcr"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf_ibm_tcr
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_thick_tcr_cli PROPERTIES TIMEOUT 240 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_fixed_tcr_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/fixed-tcr"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" fixed_tcr
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_spray_fixed_tcr_cli PROPERTIES TIMEOUT 240 PROCESSORS 4 RUN_SERIAL TRUE)
  foreach(dyn_fields 4 8 16)
    set(dyn_history_options)
    if(dyn_fields EQUAL 4)
      list(APPEND dyn_history_options "$<TARGET_FILE:v04_history_current_test>")
    endif()
    add_test(NAME v04_dyn711_${dyn_fields}_cli
      COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
        "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_dyn711_test.py"
        "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
        "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/d${dyn_fields}"
        "${hundun_repository_root}/tools/v04_evidence_validate.py"
        "$<TARGET_FILE:v04_kerosene_esf_test>" "${dyn_fields}" ${dyn_history_options})
    set_tests_properties(v04_dyn711_${dyn_fields}_cli PROPERTIES TIMEOUT 300 PROCESSORS 4 RUN_SERIAL TRUE)
  endforeach()
  set_tests_properties(v04_dyn711_16_cli PROPERTIES PROCESSORS 8)
  add_executable(v04_history_current_test integration/history_current_test.cpp)
  target_link_libraries(v04_history_current_test PRIVATE hundun_v04_core MPI::MPI_C)
  add_test(NAME v04_dyn711_remix_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_dyn711_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/dc"
      "${hundun_repository_root}/tools/v04_evidence_validate.py"
      "$<TARGET_FILE:v04_kerosene_esf_test>" 4 cold)
  set_tests_properties(v04_dyn711_remix_cli PROPERTIES TIMEOUT 120 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_dyn711_300_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_dyn711_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/d3"
      "${hundun_repository_root}/tools/v04_evidence_validate.py"
      "$<TARGET_FILE:v04_kerosene_esf_test>" 4 cold300)
  set_tests_properties(v04_dyn711_300_cli PROPERTIES TIMEOUT 120 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_dyn711_uniform_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_dyn711_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/du"
      "${hundun_repository_root}/tools/v04_evidence_validate.py"
      "$<TARGET_FILE:v04_kerosene_esf_test>" 4 quiet300)
  set_tests_properties(v04_dyn711_uniform_cli PROPERTIES TIMEOUT 120 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_jl4_tcr_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/tcr_gas_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/jl4-tcr"
      "${hundun_repository_root}/tools/v04_evidence_validate.py"
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_jl4_tcr_cli PROPERTIES TIMEOUT 240 PROCESSORS 2 RUN_SERIAL TRUE)
  add_test(NAME v04_spray_thick_esf16_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_thick_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/ker-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/thick16"
      "${hundun_repository_root}/tools/v04_evidence_validate.py" cn_be_esf_ibm_sgs
      "$<TARGET_FILE:v04_kerosene_esf_test>" 16)
  set_tests_properties(v04_spray_thick_esf16_cli PROPERTIES TIMEOUT 600 PROCESSORS 4 RUN_SERIAL TRUE)
  add_test(NAME v04_composition_balance_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/composition_balance_cli_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/esf-cn"
      "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}"
      "${CMAKE_CURRENT_BINARY_DIR}/composition-cli"
      "${hundun_repository_root}/tools/v04_evidence_validate.py")
  set_tests_properties(v04_composition_balance_cli PROPERTIES ENVIRONMENT "HF_P1_TEST=1;HF_P2_CARRIER=1" TIMEOUT 90 PROCESSORS 4 RUN_SERIAL TRUE)
endif()
foreach(coupled_case IN LISTS coupled_cli_cases)
  set(coupled_initial_state "101325,300,0,0,0,0.25")
  if(coupled_case STREQUAL "esf-cn")
    set(coupled_initial_state "101325,300,0.1,0,0,0.25")
  endif()
  if(coupled_case STREQUAL "smag" OR coupled_case MATCHES "^reacting-spray-")
    set(coupled_initial_state "101325,400,0,0,0,0.01")
  endif()
  if(coupled_case MATCHES "^reacting-spray-(esf-)?outlet$")
    set(coupled_initial_state "101325,400,0.3,0,0,0.01")
  endif()
  if(coupled_case STREQUAL "reacting-spray-esf-passive")
    set(coupled_initial_state "101325,400,0,0,0,0.01,-2")
  endif()
  add_test(NAME v04_coupled_restart_cli_${coupled_case}
    COMMAND "${CMAKE_COMMAND}"
      "-DPRODUCT=$<TARGET_FILE:hundun>"
      "-DMPIEXEC=${MPIEXEC_EXECUTABLE}"
      "-DNUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}"
      "-DCASE_ROOT=${CMAKE_CURRENT_SOURCE_DIR}/fixtures/${coupled_case}"
      "-DINITIAL_STATE=${coupled_initial_state}"
      "-DPROBE_ROOT=${CMAKE_CURRENT_BINARY_DIR}/coupled-cli-${coupled_case}"
      "-DPYTHON=${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "-DVALIDATOR=${hundun_repository_root}/tools/v04_evidence_validate.py"
      -P "${CMAKE_CURRENT_SOURCE_DIR}/integration/coupled_restart_cli_test.cmake")
  set_tests_properties(v04_coupled_restart_cli_${coupled_case} PROPERTIES TIMEOUT 60 PROCESSORS 4)
endforeach()

add_executable(v04_product_total_energy_conservation_test integration/product_total_energy_conservation_test.cpp)
target_link_libraries(v04_product_total_energy_conservation_test PRIVATE hundun_v04_core MPI::MPI_C)
add_executable(v04_mpi_unsigned_reduction_contract_test mpi/mpi_unsigned_reduction_contract_test.cpp)
target_link_libraries(v04_mpi_unsigned_reduction_contract_test PRIVATE MPI::MPI_C)
foreach(gtmc_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_total_energy_mpi_${gtmc_ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${gtmc_ranks}"
      "$<TARGET_FILE:v04_product_total_energy_conservation_test>")
  add_test(NAME v04_mpi_unsigned_reduction_${gtmc_ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${gtmc_ranks}"
      "$<TARGET_FILE:v04_mpi_unsigned_reduction_contract_test>")
  set_tests_properties(v04_product_total_energy_mpi_${gtmc_ranks}
    v04_mpi_unsigned_reduction_${gtmc_ranks} PROPERTIES PROCESSORS ${gtmc_ranks}
    TIMEOUT 90 LABELS "v04_focused")
endforeach()

add_executable(v04_product_formation_enthalpy_coupling_test integration/product_formation_enthalpy_coupling_test.cpp)
target_link_libraries(v04_product_formation_enthalpy_coupling_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(gtmc_ranks IN ITEMS 1 2 4)
  add_test(NAME v04_product_formation_coupling_mpi_${gtmc_ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${gtmc_ranks}"
      "$<TARGET_FILE:v04_product_formation_enthalpy_coupling_test>")
  set_tests_properties(v04_product_formation_coupling_mpi_${gtmc_ranks}
    PROPERTIES PROCESSORS ${gtmc_ranks} TIMEOUT 120 LABELS "v04_focused")
  add_test(NAME v04_product_c2_history_mpi_${gtmc_ranks}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${gtmc_ranks}"
      "$<TARGET_FILE:v04_product_formation_enthalpy_coupling_test>" --wave)
  set_tests_properties(v04_product_c2_history_mpi_${gtmc_ranks}
    PROPERTIES PROCESSORS ${gtmc_ranks} TIMEOUT 120 LABELS "v04_focused")
endforeach()

add_executable(v04_solver_shared_faces_test unit/solver_shared_faces_test.cpp)
target_link_libraries(v04_solver_shared_faces_test PRIVATE hundun_v04_core MPI::MPI_C)
add_test(NAME v04_solver_shared_faces COMMAND v04_solver_shared_faces_test)
set_tests_properties(v04_solver_shared_faces PROPERTIES TIMEOUT 15 LABELS "v04_focused")

add_executable(v04_cold_outlet_test mpi/cold_outlet_test.cpp)
target_link_libraries(v04_cold_outlet_test PRIVATE hundun_v04_core MPI::MPI_C)
add_executable(v04_heat_wall_test mpi/heat_wall_test.cpp)
target_link_libraries(v04_heat_wall_test PRIVATE hundun_v04_core MPI::MPI_C)
target_compile_definitions(v04_heat_wall_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
add_executable(v04_ibm_open_test mpi/ibm_open_test.cpp)
target_link_libraries(v04_ibm_open_test PRIVATE hundun_v04_core MPI::MPI_C)
target_compile_definitions(v04_ibm_open_test PRIVATE
  HUNDUN_V04_SOURCE_ROOT="${CMAKE_CURRENT_SOURCE_DIR}/..")
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_ibm_open_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_ibm_open_test>")
  set_tests_properties(v04_ibm_open_mpi_${rank_count}
    PROPERTIES PROCESSORS ${rank_count} TIMEOUT 120 LABELS "v04_focused")
  add_test(NAME v04_ibm_heat_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_ibm_open_test>" --heat)
  set_tests_properties(v04_ibm_heat_mpi_${rank_count}
    PROPERTIES PROCESSORS ${rank_count} TIMEOUT 120 LABELS "v04_focused")
  add_test(NAME v04_heat_wall_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_heat_wall_test>")
  set_tests_properties(v04_heat_wall_mpi_${rank_count}
    PROPERTIES PROCESSORS ${rank_count} TIMEOUT 120)
endforeach()
add_executable(v04_mixture_run_test mpi/mixture_run_test.cpp)
target_link_libraries(v04_mixture_run_test PRIVATE hundun_v04_core MPI::MPI_C)
add_executable(v04_esf_mixture_test mpi/esf_mixture_test.cpp)
add_executable(v04_esf_implicit_test mpi/esf_implicit_test.cpp)
add_executable(v04_esf_energy_test mpi/esf_energy_test.cpp)
add_executable(v04_cold_pressure_audit_test mpi/cold_pressure_audit_test.cpp)
target_link_libraries(v04_cold_pressure_audit_test PRIVATE hundun_v04_core MPI::MPI_C)
add_executable(v04_momentum_correction_test mpi/momentum_correction_test.cpp)
target_link_libraries(v04_momentum_correction_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_momentum_correction_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_momentum_correction_test>"
      ${MPIEXEC_POSTFLAGS}
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/momentum-correction")
  set_tests_properties(v04_momentum_correction_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
endforeach()

add_executable(v04_mixture_audit_test mpi/mixture_audit_test.cpp)
target_link_libraries(v04_mixture_audit_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_mixture_audit_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_mixture_audit_test>"
      ${MPIEXEC_POSTFLAGS}
      "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/momentum-correction")
  set_tests_properties(v04_mixture_audit_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
endforeach()
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_cold_pressure_audit_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_cold_pressure_audit_test>")
  set_tests_properties(v04_cold_pressure_audit_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
endforeach()
target_link_libraries(v04_esf_energy_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_energy_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_energy_test>")
  set_tests_properties(v04_esf_energy_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
  add_test(NAME v04_esf_energy_flux_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_energy_test>" --pressure-flux)
  set_tests_properties(v04_esf_energy_flux_mpi_${rank_count} PROPERTIES
    ENVIRONMENT "HF_P1_TEST=1" PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
  add_test(NAME v04_esf_energy_trace_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_energy_test>" --trace)
  set_tests_properties(v04_esf_energy_trace_mpi_${rank_count} PROPERTIES
    ENVIRONMENT "HF_P1_TEST=1" PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
endforeach()
add_executable(v04_esf_flux_test mpi/esf_flux_test.cpp)
target_link_libraries(v04_esf_flux_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_flux_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_flux_test>")
  set_tests_properties(v04_esf_flux_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120)
  add_test(NAME v04_esf_local_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_flux_test>")
  set_tests_properties(v04_esf_local_mpi_${rank_count} PROPERTIES
    PROCESSORS ${rank_count} RUN_SERIAL TRUE TIMEOUT 120
    ENVIRONMENT "HF_P1_TEST=1;HF_P1_SPARSE=1;HF_P2_COMPONENTS=1;HF_P2_CARRIER=1;HF_P3_REMAP=1;HF_P4_LINES=1;HF_P5_EXCHANGE=1;HF_P6_FLUX=1;HF_P9_LOCAL=1")
endforeach()
add_executable(v04_esf_source_test mpi/esf_source_test.cpp)
target_link_libraries(v04_esf_source_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_source_mpi_${rank_count}
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${rank_count}
      "$<TARGET_FILE:v04_esf_source_test>")
  set_tests_properties(v04_esf_source_mpi_${rank_count} PROPERTIES TIMEOUT 120)
endforeach()
target_link_libraries(v04_esf_implicit_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_implicit_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_esf_implicit_test>")
  set_tests_properties(v04_esf_implicit_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  foreach(pressure_mode IN ITEMS pressure pressure-history reacting-cn pasr-cn)
    add_test(NAME v04_esf_${pressure_mode}_mpi_${rank_count}
      COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
        "$<TARGET_FILE:v04_esf_implicit_test>" "--${pressure_mode}")
    set_tests_properties(v04_esf_${pressure_mode}_mpi_${rank_count}
      PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
    if(pressure_mode STREQUAL "reacting-cn")
      set_tests_properties(v04_esf_${pressure_mode}_mpi_${rank_count}
        PROPERTIES ENVIRONMENT "HF_P1_TEST=1")
    endif()
  endforeach()
endforeach()
add_executable(v04_statistical_roundoff_test unit/statistical_roundoff_test.cpp)
target_link_libraries(v04_statistical_roundoff_test PRIVATE hundun_v04_core)
add_test(NAME v04_statistical_roundoff COMMAND v04_statistical_roundoff_test)
target_link_libraries(v04_esf_mixture_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_esf_mixture_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_esf_mixture_test>")
  set_tests_properties(v04_esf_mixture_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_esf_zero_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_esf_mixture_test>" --zero)
  set_tests_properties(v04_esf_zero_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_mixture_run_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_mixture_run_test>")
  set_tests_properties(v04_mixture_run_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
  add_test(NAME v04_cold_outlet_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_cold_outlet_test>")
  set_tests_properties(v04_cold_outlet_mpi_${rank_count}
    PROPERTIES PROCESSORS "${rank_count}" TIMEOUT 120 RUN_SERIAL TRUE)
endforeach()

add_executable(v04_statistical_energy_workspace_test unit/statistical_energy_workspace_test.cpp)
target_include_directories(v04_statistical_energy_workspace_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_statistical_energy_workspace_test PRIVATE hundun_v04_test_core)
add_test(NAME v04_statistical_energy_workspace COMMAND v04_statistical_energy_workspace_test)
set_tests_properties(v04_statistical_energy_workspace PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_kerosene_test unit/models_spray_kerosene_test.cpp)
target_include_directories(v04_models_spray_kerosene_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_kerosene_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_kerosene COMMAND v04_models_spray_kerosene_test)
set_tests_properties(v04_models_spray_kerosene PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_density_test unit/models_spray_density_test.cpp)
target_include_directories(v04_models_spray_density_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_density_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_density COMMAND v04_models_spray_density_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset")
set_tests_properties(v04_models_spray_density PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_caloric_test unit/models_spray_caloric_test.cpp)
target_include_directories(v04_models_spray_caloric_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_caloric_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_caloric COMMAND v04_models_spray_caloric_test
  "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/synthetic-liquid-alpha.asset")
set_tests_properties(v04_models_spray_caloric PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_film_thick_test unit/models_spray_film_thick_test.cpp)
target_include_directories(v04_models_spray_film_thick_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_film_thick_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_film_thick COMMAND v04_models_spray_film_thick_test)
set_tests_properties(v04_models_spray_film_thick PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_interval_test unit/models_spray_interval_test.cpp)
target_include_directories(v04_models_spray_interval_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_interval_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_interval COMMAND v04_models_spray_interval_test)
set_tests_properties(v04_models_spray_interval PROPERTIES TIMEOUT 15)

add_executable(v04_models_spray_remap_test unit/models_spray_remap_test.cpp)
target_include_directories(v04_models_spray_remap_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_models_spray_remap_test PRIVATE hundun_v04_core)
add_test(NAME v04_models_spray_remap COMMAND v04_models_spray_remap_test)
set_tests_properties(v04_models_spray_remap PROPERTIES TIMEOUT 15)

if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_test(NAME v04_spray_remap_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/spray_remap_test.py"
      "${hundun_repository_root}/tools/v04_spray_remap.py"
      "$<TARGET_FILE:v04_spray_remap>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures")
  set_tests_properties(v04_spray_remap_cli PROPERTIES TIMEOUT 60)
endif()

add_executable(v04_runtime_executable_test integration/runtime_executable_test.cpp)
target_include_directories(v04_runtime_executable_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_runtime_executable_test PRIVATE hundun_v04_core MPI::MPI_C)
add_test(NAME v04_runtime_executable COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/integration/runtime_executable_test.py"
  "$<TARGET_FILE:v04_runtime_executable_test>")
set_tests_properties(v04_runtime_executable PROPERTIES TIMEOUT 60)

add_test(NAME v04_archive_identity COMMAND "${CMAKE_COMMAND}"
  "-DWORK=${CMAKE_CURRENT_BINARY_DIR}/archive-meta"
  -P "${hundun_repository_root}/cmake/tests/archive_identity_test.cmake")
set_tests_properties(v04_archive_identity PROPERTIES TIMEOUT 15)

add_test(NAME v04_case_pack_files COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/integration/case_pack_test.py"
  "${hundun_repository_root}/tools/v04_case_pack.py")
set_tests_properties(v04_case_pack_files PROPERTIES TIMEOUT 15)

add_test(NAME v04_vtk_mask_cli COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
  "${CMAKE_CURRENT_SOURCE_DIR}/integration/vtk_mask_test.py")
set_tests_properties(v04_vtk_mask_cli PROPERTIES TIMEOUT 30)

if(HUNDUN_V04_PYTHON_EXECUTABLE)
  foreach(hundun_app_interface IN ITEMS control run)
    add_test(NAME v04_app_${hundun_app_interface}_cli COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/app_${hundun_app_interface}_test.py"
      "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
    set_tests_properties(v04_app_${hundun_app_interface}_cli PROPERTIES PROCESSORS 4 TIMEOUT 120)
  endforeach()
endif()

add_executable(v04_legacy_vtk_test integration/legacy_vtk_test.cpp)
target_link_libraries(v04_legacy_vtk_test PRIVATE hundun_v04_core MPI::MPI_C)
if(HUNDUN_V04_PYTHON_EXECUTABLE)
  add_test(NAME v04_restart_info_cli COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/restart_info_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
  set_tests_properties(v04_restart_info_cli PROPERTIES PROCESSORS 2 TIMEOUT 90)
endif()
add_executable(v04_gas_cfl_probe integration/gas_cfl_probe.cpp)
target_link_libraries(v04_gas_cfl_probe PRIVATE hundun_v04_core)

add_test(NAME v04_gas_cfl_policy_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_cfl_policy_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_gas_cfl_policy_cli PROPERTIES PROCESSORS 4 TIMEOUT 180 RUN_SERIAL TRUE)

add_test(NAME v04_gas_outer_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_outer_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_gas_outer_cli PROPERTIES PROCESSORS 4 TIMEOUT 180 RUN_SERIAL TRUE)

add_executable(v04_gas_time_probe integration/gas_time_probe.cpp)
target_link_libraries(v04_gas_time_probe PRIVATE hundun_v04_core)

add_executable(v04_gas_iccg_probe integration/gas_iccg_probe.cpp)
target_link_libraries(v04_gas_iccg_probe PRIVATE hundun_v04_core)
add_executable(v04_gas_iccg_test integration/gas_iccg_test.cpp)
target_link_libraries(v04_gas_iccg_test PRIVATE hundun_v04_core)
add_test(NAME v04_gas_iccg COMMAND v04_gas_iccg_test)
set_tests_properties(v04_gas_iccg PROPERTIES TIMEOUT 30 LABELS v04_focused)
add_executable(v04_iccg_matrix_test mpi/iccg_matrix_test.cpp)
target_link_libraries(v04_iccg_matrix_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_iccg_matrix_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
      "$<TARGET_FILE:v04_iccg_matrix_test>")
  set_tests_properties(v04_iccg_matrix_mpi_${rank_count}
    PROPERTIES PROCESSORS ${rank_count} TIMEOUT 60 LABELS v04_focused)
endforeach()
add_test(NAME v04_gas_iccg_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_iccg_cli_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_gas_iccg_cli PROPERTIES PROCESSORS 4 TIMEOUT 240 RUN_SERIAL TRUE)
add_test(NAME v04_gas_passive_cli
  COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
    "${CMAKE_CURRENT_SOURCE_DIR}/integration/gas_passive_test.py"
    "$<TARGET_FILE:hundun>" "${MPIEXEC_EXECUTABLE}")
set_tests_properties(v04_gas_passive_cli PROPERTIES PROCESSORS 4 TIMEOUT 240 RUN_SERIAL TRUE)

add_executable(v04_chem_batch_test mpi/chem_batch_test.cpp)
target_include_directories(v04_chem_batch_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(v04_chem_batch_test PRIVATE hundun_v04_core MPI::MPI_C)
foreach(rank_count 1 2 4)
  add_test(NAME v04_chem_batch_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}" "$<TARGET_FILE:v04_chem_batch_test>")
  set_tests_properties(v04_chem_batch_mpi_${rank_count} PROPERTIES TIMEOUT 30 PROCESSORS ${rank_count})
endforeach()

if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_test(NAME v04_hot_cli
    COMMAND "${HUNDUN_V04_PYTHON_EXECUTABLE}"
      "${CMAKE_CURRENT_SOURCE_DIR}/integration/hot_test.py"
      "$<TARGET_FILE:hundun>" "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/jl4-flow"
      "${MPIEXEC_EXECUTABLE}" "${CMAKE_CURRENT_BINARY_DIR}/hot"
      "${hundun_repository_root}/tools/v04_evidence_validate.py"
      "$<TARGET_FILE:v04_kerosene_esf_test>")
  set_tests_properties(v04_hot_cli PROPERTIES TIMEOUT 180 PROCESSORS 4 RUN_SERIAL TRUE)
endif()

add_executable(v04_striped_batch_mpi_test mpi/striped_batch_mpi_test.cpp)
target_link_libraries(v04_striped_batch_mpi_test PRIVATE hundun_v04_test_core MPI::MPI_C)
foreach(rank_count IN ITEMS 1 2 4)
  add_test(NAME v04_striped_batch_mpi_${rank_count}
    COMMAND "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "${rank_count}"
            ${MPIEXEC_PREFLAGS} "$<TARGET_FILE:v04_striped_batch_mpi_test>" ${MPIEXEC_POSTFLAGS})
  set_tests_properties(v04_striped_batch_mpi_${rank_count} PROPERTIES TIMEOUT 30 PROCESSORS "${rank_count}")
endforeach()
