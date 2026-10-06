cmake_minimum_required(VERSION 3.28)

project(actoralign LANGUAGES C CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)
find_package(CAF 1.1 CONFIG QUIET COMPONENTS core)

include(cmake/htslib.cmake)

FetchContent_Declare(
  CLI11
  GIT_REPOSITORY https://github.com/CLIUtils/CLI11.git
  GIT_TAG v2.6.2
  GIT_SHALLOW TRUE
)

set(HWY_ENABLE_TESTS OFF CACHE BOOL "" FORCE)
set(HWY_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
set(HWY_ENABLE_CONTRIB OFF CACHE BOOL "" FORCE)
set(HWY_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
FetchContent_Declare(
  highway
  GIT_REPOSITORY https://github.com/google/highway.git
  GIT_TAG 1.4.0
  GIT_SHALLOW TRUE
)

FetchContent_MakeAvailable(CLI11 highway)
set_target_properties(hwy_list_targets hwy_test PROPERTIES EXCLUDE_FROM_ALL TRUE)

if(NOT CAF_FOUND)
  set(CAF_ENABLE_EXAMPLES OFF CACHE BOOL "" FORCE)
  set(CAF_ENABLE_IO_MODULE OFF CACHE BOOL "" FORCE)
  set(CAF_ENABLE_NET_MODULE OFF CACHE BOOL "" FORCE)
  set(CAF_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    CAF
    GIT_REPOSITORY https://github.com/actor-framework/actor-framework.git
    GIT_TAG 1.1.0
    GIT_SHALLOW TRUE
  )
  FetchContent_MakeAvailable(CAF)
endif()

add_library(actoralign_core
  src/base.cpp
  src/seq.cpp
  src/align.cpp
  src/simd.cpp
  src/out.cpp
  src/run.cpp
)

target_compile_features(actoralign_core PUBLIC cxx_std_23)
target_link_libraries(actoralign_core PRIVATE hwy CAF::core HTSlib::HTSlib)
target_include_directories(actoralign_core PUBLIC src/)

add_executable(actoralign src/main.cpp)
target_link_libraries(actoralign PRIVATE actoralign_core CLI11::CLI11)

option(ACTORALIGN_BUILD_BENCHMARKS "Build the Google Benchmark kernel suite" OFF)
if(ACTORALIGN_BUILD_BENCHMARKS)
  set(BENCHMARK_ENABLE_TESTING OFF CACHE BOOL "" FORCE)
  set(BENCHMARK_ENABLE_INSTALL OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    benchmark
    GIT_REPOSITORY https://github.com/google/benchmark.git
    GIT_TAG v1.9.1
    GIT_SHALLOW TRUE
  )
  FetchContent_MakeAvailable(benchmark)
  include(cmake/benchlibs.cmake)
  add_executable(actoralign-bench benchmarks/kernels.cpp benchmarks/libs.cpp ${BENCHLIB_SOURCES})
  target_link_libraries(actoralign-bench PRIVATE actoralign_core benchmark::benchmark ${BENCHLIB_LIBRARIES})
  target_include_directories(actoralign-bench PRIVATE ${BENCHLIB_INCLUDES})
  target_compile_definitions(actoralign-bench PRIVATE ${BENCHLIB_DEFINITIONS})
  add_executable(actoralign-executors benchmarks/executors.cpp)
  target_link_libraries(actoralign-executors PRIVATE actoralign_core benchmark::benchmark)
endif()

include(CTest)
if(BUILD_TESTING)
  add_executable(actoralign-tests tests/tests.cpp)
  target_link_libraries(actoralign-tests PRIVATE actoralign_core hwy)
  add_test(NAME unit COMMAND actoralign-tests)
  find_package(Python3 QUIET COMPONENTS Interpreter)
  if(Python3_Interpreter_FOUND)
    add_test(NAME end-to-end
      COMMAND "${Python3_EXECUTABLE}" "${CMAKE_CURRENT_SOURCE_DIR}/tests/runtime.py"
              $<TARGET_FILE:actoralign> --workdir "${CMAKE_CURRENT_BINARY_DIR}/test-output")
    set_tests_properties(end-to-end PROPERTIES TIMEOUT 120)
  endif()
endif()
