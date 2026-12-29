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

add_executable(mesh_metric_test unit/mesh_metric_test.cpp)
target_compile_features(mesh_metric_test PRIVATE cxx_std_17)
target_include_directories(mesh_metric_test PRIVATE
  "${CMAKE_CURRENT_SOURCE_DIR}/../include" "${CMAKE_CURRENT_SOURCE_DIR}/../src")
add_test(NAME mesh_metric COMMAND mesh_metric_test)

# Supplied GTMC input, invoked explicitly without a legacy driver regression.
if(HUNDUN_ENABLE_REACTING_CANTERA)
  add_executable(gas_fields_test integration/gas_fields.cpp)
  target_compile_definitions(gas_fields_test PRIVATE HUNDUN_REACTING_CANTERA=1)
  target_include_directories(gas_fields_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
  target_link_libraries(gas_fields_test PRIVATE hundun_solver hundun_portable_cantera)
endif()

add_executable(flow_acoustic_test unit/flow_acoustic_test.cpp)
target_compile_features(flow_acoustic_test PRIVATE cxx_std_20)
target_include_directories(flow_acoustic_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
add_test(NAME flow_acoustic COMMAND flow_acoustic_test)
