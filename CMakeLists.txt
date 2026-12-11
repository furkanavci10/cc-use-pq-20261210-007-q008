cmake_minimum_required(VERSION 3.25)
if(NOT DEFINED CMAKE_CXX_COMPILER AND NOT DEFINED ENV{CXX})
  set(CMAKE_CXX_COMPILER /usr/bin/clang++-14 CACHE FILEPATH "C++ compiler")
endif()
project(thermal_handoff LANGUAGES CXX)
option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
add_compile_options(-Wall -Wextra -Wpedantic -Werror)
if(THERMAL_ASAN)
  add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
  add_link_options(-fsanitize=address -no-pie)
endif()
add_library(thermal
  model/config.cpp
  thermal/operator.cpp
  thermal/integrate.cpp
  evidence/exposure.cpp
  evidence/field-review.cpp
  evidence/survey.cpp
  continuity/checkpoint.cpp
  continuity/report.cpp
  continuity/files.cpp
  batch/settlement.cpp)
target_include_directories(thermal PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
add_executable(thermal-handoff app/main.cpp)
target_link_libraries(thermal-handoff PRIVATE thermal)
include(CTest)
if(BUILD_TESTING)
  add_executable(thermal-tests tests/main.cpp tests/numerics.cpp tests/continuity.cpp tests/contract.cpp tests/batch.cpp)
  target_link_libraries(thermal-tests PRIVATE thermal)
  foreach(suite numerics continuity contract batch)
    add_test(NAME ${suite} COMMAND thermal-tests ${suite})
  endforeach()
  add_test(NAME representative-boundary COMMAND thermal-handoff run
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  add_test(NAME representative-verification COMMAND thermal-handoff verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/handoff.therm" "${CMAKE_CURRENT_BINARY_DIR}/handoff.report")
  set_tests_properties(representative-verification PROPERTIES DEPENDS representative-boundary)
  add_test(NAME batch-adjacent-settle COMMAND thermal-handoff settle
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-adjacent.therm"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-adjacent.pickup"
    "${CMAKE_CURRENT_BINARY_DIR}/batch-adjacent.report")
  add_test(NAME batch-adjacent-verify COMMAND thermal-handoff settle-verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-adjacent.therm"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-adjacent.pickup"
    "${CMAKE_CURRENT_BINARY_DIR}/batch-adjacent.report")
  set_tests_properties(batch-adjacent-verify PROPERTIES DEPENDS batch-adjacent-settle)
  add_test(NAME batch-separated-settle COMMAND thermal-handoff settle
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-separated.therm"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-separated.pickup"
    "${CMAKE_CURRENT_BINARY_DIR}/batch-separated.report")
  add_test(NAME batch-separated-verify COMMAND thermal-handoff settle-verify
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-separated.therm"
    "${CMAKE_CURRENT_SOURCE_DIR}/fixtures/batch-separated.pickup"
    "${CMAKE_CURRENT_BINARY_DIR}/batch-separated.report")
  set_tests_properties(batch-separated-verify PROPERTIES DEPENDS batch-separated-settle)
  add_test(NAME batch-recovery-flow COMMAND sh
    "${CMAKE_CURRENT_SOURCE_DIR}/tools/batch-flow.sh"
    "$<TARGET_FILE:thermal-handoff>" "${CMAKE_CURRENT_SOURCE_DIR}"
    "${CMAKE_CURRENT_BINARY_DIR}/batch-flow")
endif()
