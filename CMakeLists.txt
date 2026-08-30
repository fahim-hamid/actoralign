cmake_minimum_required(VERSION 3.24)

project(actoralign LANGUAGES CXX)

include(FetchContent)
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

add_library(actoralign_lib
  src/arena.cpp
  src/batch.cpp
  src/score.cpp
  src/store.cpp
  src/traceback.cpp

  src/kernels/antidiagonal.cpp
  src/kernels/interseq.cpp
  src/kernels/scalar.cpp
  src/kernels/scan.cpp
  src/kernels/striped.cpp
)

target_compile_features(actoralign_lib PUBLIC cxx_std_23)
target_link_libraries(actoralign_lib PUBLIC hwy)
target_include_directories(actoralign_lib PUBLIC src/)

add_executable(actoralign src/main.cpp)
target_compile_features(actoralign PRIVATE cxx_std_23)
target_link_libraries(actoralign PRIVATE actoralign_lib CLI11::CLI11)

enable_testing()
add_executable(kernel_test tests/kernel_test.cpp)
target_compile_features(kernel_test PRIVATE cxx_std_23)
target_link_libraries(kernel_test PRIVATE actoralign_lib)
add_test(NAME kernel_test COMMAND kernel_test)

add_executable(traceback_test tests/traceback_test.cpp)
target_compile_features(traceback_test PRIVATE cxx_std_23)
target_link_libraries(traceback_test PRIVATE actoralign_lib)
add_test(NAME traceback_test COMMAND traceback_test)

add_executable(kernel_bench benchmarks/kernel_bench.cpp)
target_compile_features(kernel_bench PRIVATE cxx_std_23)
target_link_libraries(kernel_bench PRIVATE actoralign_lib)

add_executable(traceback_bench benchmarks/traceback_bench.cpp)
target_compile_features(traceback_bench PRIVATE cxx_std_23)
target_link_libraries(traceback_bench PRIVATE actoralign_lib)
