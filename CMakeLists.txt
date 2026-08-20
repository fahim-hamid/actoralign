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

add_executable(actoralign
  src/arena.cpp
  src/batch.cpp
  src/main.cpp
  src/score.cpp
  src/store.cpp

  src/kernels/antidiagonal.cpp
  src/kernels/interseq.cpp
  src/kernels/scalar.cpp
  src/kernels/scan.cpp
  src/kernels/striped.cpp
)

target_compile_features(actoralign PRIVATE cxx_std_23)
target_link_libraries(actoralign PRIVATE hwy CLI11::CLI11)
target_include_directories(actoralign PRIVATE src/)
