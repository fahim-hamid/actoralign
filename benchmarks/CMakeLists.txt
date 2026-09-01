cmake_minimum_required(VERSION 3.24)

project(actoralign_benchmarks LANGUAGES CXX)

include(FetchContent)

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
FetchContent_MakeAvailable(highway)

add_library(actoralign_kernel_lib
  ../src/arena.cpp
  ../src/score.cpp
  ../src/traceback.cpp
  ../src/kernels/antidiagonal.cpp
  ../src/kernels/interseq.cpp
  ../src/kernels/scalar.cpp
  ../src/kernels/scan.cpp
  ../src/kernels/striped.cpp
)
target_compile_features(actoralign_kernel_lib PUBLIC cxx_std_23)
target_link_libraries(actoralign_kernel_lib PUBLIC hwy)
target_include_directories(actoralign_kernel_lib PUBLIC ../src)

add_executable(kernel_bench kernel_bench.cpp)
target_link_libraries(kernel_bench PRIVATE actoralign_kernel_lib)

if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../tests/iupac_test.cpp")
  enable_testing()
  add_executable(iupac_test ../tests/iupac_test.cpp)
  target_link_libraries(iupac_test PRIVATE actoralign_kernel_lib)
  add_test(NAME iupac_test COMMAND iupac_test)
endif()
