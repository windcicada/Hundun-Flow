# SPDX-License-Identifier: Apache-2.0
# COAST transport response on a deterministic, non-orthogonal block.
add_executable(pdf_group_test unit/pdf_group_test.cpp)
target_include_directories(pdf_group_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(pdf_group_test PRIVATE hundun_solver)
add_test(NAME pdf_group COMMAND pdf_group_test)

# Only the model math and its own trial state. No legacy driver regression.
foreach(model IN ITEMS tcr tcr_dynamic tcr_dyn711)
  add_executable(${model}_test unit/models_${model}_test.cpp)
  target_include_directories(${model}_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(${model}_test PRIVATE hundun_solver)
  add_test(NAME ${model} COMMAND ${model}_test)
endforeach()

foreach(mesh IN ITEMS mesh_metric mesh_hex mesh_refine)
  add_executable(${mesh}_test unit/${mesh}_test.cpp)
  target_compile_features(${mesh}_test PRIVATE cxx_std_17)
  target_include_directories(${mesh}_test PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}/../include" "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  add_test(NAME ${mesh} COMMAND ${mesh}_test)
endforeach()

add_executable(bc_wall_normal_test unit/bc_wall_normal_test.cpp)
target_include_directories(bc_wall_normal_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(bc_wall_normal_test PRIVATE hundun_solver)
add_test(NAME bc_wall_normal COMMAND bc_wall_normal_test)

add_executable(bc_oriented_test unit/bc_oriented_test.cpp)
target_include_directories(bc_oriented_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(bc_oriented_test PRIVATE hundun_solver)
add_test(NAME bc_oriented COMMAND bc_oriented_test)

add_executable(mesh_locate_test unit/mesh_locate_test.cpp)
target_include_directories(mesh_locate_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(mesh_locate_test PRIVATE hundun_solver)
add_test(NAME mesh_locate COMMAND mesh_locate_test)
add_executable(mesh_crossing_test unit/mesh_crossing_test.cpp)
target_include_directories(mesh_crossing_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(mesh_crossing_test PRIVATE hundun_solver)
add_test(NAME mesh_crossing COMMAND mesh_crossing_test)

add_executable(spray_meter_test unit/spray_meter_test.cpp)
target_include_directories(spray_meter_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(spray_meter_test PRIVATE hundun_solver)
add_test(NAME spray_meter COMMAND spray_meter_test)

add_executable(spray_heat_test unit/spray_heat_test.cpp)
target_include_directories(spray_heat_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(spray_heat_test PRIVATE hundun_solver)
add_test(NAME spray_heat COMMAND spray_heat_test)

add_executable(spray_phase_test unit/spray_phase_test.cpp)
target_include_directories(spray_phase_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(spray_phase_test PRIVATE hundun_solver)
add_test(NAME spray_phase COMMAND spray_phase_test)

add_executable(discrete_hybrid_test unit/discrete_hybrid_test.cpp)
target_include_directories(discrete_hybrid_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(discrete_hybrid_test PRIVATE hundun_solver)
add_test(NAME discrete_hybrid COMMAND discrete_hybrid_test)

add_executable(discrete_acoustic_test unit/discrete_acoustic_test.cpp)
target_include_directories(discrete_acoustic_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(discrete_acoustic_test PRIVATE hundun_solver)
add_test(NAME discrete_acoustic COMMAND discrete_acoustic_test)

add_executable(thermo_remap_test unit/thermo_remap_test.cpp)
target_include_directories(thermo_remap_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(thermo_remap_test PRIVATE hundun_solver)
add_test(NAME thermo_remap COMMAND thermo_remap_test)

add_executable(discrete_projection_test unit/discrete_projection_test.cpp)
target_include_directories(discrete_projection_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(discrete_projection_test PRIVATE hundun_solver)
add_test(NAME discrete_projection COMMAND discrete_projection_test)

add_executable(flow_block_response_test unit/flow_block_response_test.cpp)
target_include_directories(flow_block_response_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_response_test PRIVATE hundun_solver)
add_test(NAME flow_block_response COMMAND flow_block_response_test)

add_executable(flow_block_impedance_test unit/flow_block_impedance_test.cpp)
target_include_directories(flow_block_impedance_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_impedance_test PRIVATE hundun_solver)
add_test(NAME flow_block_impedance COMMAND flow_block_impedance_test)

add_executable(flow_block_guard_test unit/flow_block_guard_test.cpp)
target_include_directories(flow_block_guard_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_guard_test PRIVATE hundun_solver)
add_test(NAME flow_block_guard COMMAND flow_block_guard_test)

add_executable(flow_block_inlet_test unit/flow_block_inlet_test.cpp)
target_include_directories(flow_block_inlet_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_inlet_test PRIVATE hundun_solver)
add_test(NAME flow_block_inlet COMMAND flow_block_inlet_test)

add_executable(chem_bracket_test unit/chem_bracket_test.cpp)
target_include_directories(chem_bracket_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(chem_bracket_test PRIVATE hundun_solver)
add_test(NAME chem_bracket COMMAND chem_bracket_test)

add_executable(flow_block_tangent_test unit/flow_block_tangent_test.cpp)
target_include_directories(flow_block_tangent_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_tangent_test PRIVATE hundun_solver)
add_test(NAME flow_block_tangent COMMAND flow_block_tangent_test)

add_executable(flow_block_flux_test unit/flow_block_flux_test.cpp)
target_include_directories(flow_block_flux_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_flux_test PRIVATE hundun_solver)
add_test(NAME flow_block_flux COMMAND flow_block_flux_test)

add_executable(flow_block_ark_test unit/flow_block_ark_test.cpp)
target_include_directories(flow_block_ark_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(flow_block_ark_test PRIVATE hundun_solver)
add_test(NAME flow_block_ark COMMAND flow_block_ark_test)

add_executable(chem_schedule_test unit/chem_schedule_test.cpp)
target_include_directories(chem_schedule_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_compile_features(chem_schedule_test PRIVATE cxx_std_17)
add_test(NAME chem_schedule COMMAND chem_schedule_test)

add_executable(turb_metric_test unit/turb_metric_test.cpp)
target_include_directories(turb_metric_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(turb_metric_test PRIVATE hundun_solver)
add_test(NAME turb_metric COMMAND turb_metric_test)

add_executable(bc_viscous_test unit/bc_viscous_test.cpp)
target_include_directories(bc_viscous_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(bc_viscous_test PRIVATE hundun_solver)
add_test(NAME bc_viscous COMMAND bc_viscous_test)

add_executable(supersonic_viscous_test unit/supersonic_viscous_test.cpp)
target_include_directories(supersonic_viscous_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(supersonic_viscous_test PRIVATE hundun_solver)
add_test(NAME supersonic_viscous COMMAND supersonic_viscous_test)
# Integration probes share production partitioning and MPI services.
add_executable(discrete_reconstruct_test EXCLUDE_FROM_ALL mpi/discrete_reconstruct_test.cpp)
target_include_directories(discrete_reconstruct_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(discrete_reconstruct_test PRIVATE hundun_solver)
add_executable(discrete_composite_test EXCLUDE_FROM_ALL mpi/discrete_composite_test.cpp)
target_include_directories(discrete_composite_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(discrete_composite_test PRIVATE hundun_solver)
foreach(probe IN ITEMS linear_block block_pressure parcel_cells parcel_sites)
  add_executable(${probe} EXCLUDE_FROM_ALL integration/${probe}.cpp)
  target_include_directories(${probe} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(${probe} PRIVATE hundun_solver)
endforeach()

# Supplied partitioned mesh, STL and prepared thermodynamic input.
add_executable(mesh_operators EXCLUDE_FROM_ALL integration/mesh_operators.cpp)
target_include_directories(mesh_operators PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(mesh_operators PRIVATE hundun_solver)

# Supplied GTMC input, invoked explicitly without a legacy driver regression.
if(HUNDUN_ENABLE_REACTING_CANTERA)
  target_compile_definitions(mesh_operators PRIVATE HUNDUN_REACTING_CANTERA=1)
  add_executable(gas_fields_test integration/gas_fields.cpp)
  target_compile_definitions(gas_fields_test PRIVATE HUNDUN_REACTING_CANTERA=1)
  target_include_directories(gas_fields_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(gas_fields_test PRIVATE hundun_solver hundun_portable_cantera)
  add_executable(chem_rate_plan_test unit/chem_rate_plan_test.cpp)
  target_compile_definitions(chem_rate_plan_test PRIVATE HUNDUN_REACTING_CANTERA=1)
  target_include_directories(chem_rate_plan_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(chem_rate_plan_test PRIVATE hundun_solver hundun_portable_cantera)
  set(rate_mechanism "${CMAKE_CURRENT_SOURCE_DIR}/../examples/gtmc/jl4.yaml")
  file(SHA256 "${rate_mechanism}" rate_digest)
  add_test(NAME chem_rate_plan COMMAND chem_rate_plan_test "${rate_mechanism}" "${rate_digest}")
endif()

add_executable(flow_acoustic_test unit/flow_acoustic_test.cpp)
target_compile_features(flow_acoustic_test PRIVATE cxx_std_20)
target_include_directories(flow_acoustic_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
add_test(NAME flow_acoustic COMMAND flow_acoustic_test)
