cmake_minimum_required(VERSION 3.16)
project(ThermalReplay VERSION 1.0 LANGUAGES CXX)

option(THERMAL_ASAN "Enable AddressSanitizer" OFF)
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(THERMAL_ASAN)
    if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        message(FATAL_ERROR "THERMAL_ASAN requires Clang")
    endif()
    add_compile_options(-fsanitize=address -fno-omit-frame-pointer -fno-pie)
    add_link_options(-fsanitize=address -no-pie)
endif()
add_compile_options(-Wall -Wextra -Wpedantic)

add_library(thermal
    plans/plan.cpp
    plans/reader.cpp
    physics/mesh.cpp
    physics/advance.cpp
    audit/ledger.cpp
    audit/dose.cpp
    audit/report.cpp
    replay/checkpoint.cpp
    replay/run.cpp
    replay/dose_study.cpp)
target_include_directories(thermal PUBLIC ${PROJECT_SOURCE_DIR})
add_executable(thermal-replay app/main.cpp)
target_link_libraries(thermal-replay PRIVATE thermal)

include(CTest)
if(BUILD_TESTING)
    add_executable(plan-tests tests/plan_tests.cpp)
    target_link_libraries(plan-tests PRIVATE thermal)
    add_test(NAME plan-contract COMMAND plan-tests)
    add_executable(physics-tests tests/physics_tests.cpp)
    target_link_libraries(physics-tests PRIVATE thermal)
    add_test(NAME independent-reference COMMAND physics-tests)
    add_executable(replay-tests tests/replay_tests.cpp)
    target_link_libraries(replay-tests PRIVATE thermal)
    add_test(NAME replay-ledger COMMAND replay-tests)
    add_executable(dose-tests tests/dose_tests.cpp)
    target_link_libraries(dose-tests PRIVATE thermal)
    add_test(NAME dose-reference COMMAND dose-tests)
    add_test(NAME cli-resume COMMAND ${CMAKE_COMMAND}
        -DPROGRAM=$<TARGET_FILE:thermal-replay>
        -DCASE=${PROJECT_SOURCE_DIR}/fixtures/rack.plan
        -DROOT=${CMAKE_CURRENT_BINARY_DIR}/cli-output
        -P ${PROJECT_SOURCE_DIR}/tests/cli.cmake)
    add_test(NAME dose-cli-budget COMMAND ${CMAKE_COMMAND}
        -DPROGRAM=$<TARGET_FILE:thermal-replay>
        -DPULSE=${PROJECT_SOURCE_DIR}/fixtures/dose_pulse.plan
        -DNOOVER=${PROJECT_SOURCE_DIR}/fixtures/dose_noover.plan
        -DROOT=${CMAKE_CURRENT_BINARY_DIR}/dose-cli-output
        -P ${PROJECT_SOURCE_DIR}/tools/dose_acceptance.cmake)
endif()
