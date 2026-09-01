cmake_minimum_required(VERSION 3.24)

project(actoralign LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)
find_package(PkgConfig REQUIRED)
pkg_check_modules(HTSLIB REQUIRED IMPORTED_TARGET htslib)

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
  src/align.cpp
  src/arena.cpp
  src/batch.cpp
  src/output.cpp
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
target_link_libraries(actoralign_lib PUBLIC hwy PRIVATE PkgConfig::HTSLIB)
target_include_directories(actoralign_lib PUBLIC src/)

add_executable(actoralign src/main.cpp)
target_link_libraries(actoralign PRIVATE actoralign_lib CLI11::CLI11)

enable_testing()

add_executable(iupac_test tests/iupac_test.cpp)
target_link_libraries(iupac_test PRIVATE actoralign_lib)
add_test(NAME iupac_test COMMAND iupac_test)

add_executable(kernel_bench benchmarks/kernel_bench.cpp)
target_link_libraries(kernel_bench PRIVATE actoralign_lib)
