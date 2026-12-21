# SPDX-License-Identifier: Apache-2.0
# COAST transport response on a deterministic, non-orthogonal block.
add_executable(pdf_group_test unit/pdf_group_test.cpp)
target_include_directories(pdf_group_test PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/../src")
target_link_libraries(pdf_group_test PRIVATE hundun_solver)
add_test(NAME pdf_group COMMAND pdf_group_test)
