cmake_minimum_required(VERSION 3.24)

project(actoralign LANGUAGES CXX)

set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

include(FetchContent)
find_package(PkgConfig REQUIRED)
pkg_check_modules(HTSLIB REQUIRED IMPORTED_TARGET htslib)
find_package(CAF 1.1 CONFIG QUIET COMPONENTS core)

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
  src/instrument.cpp
  src/input/input.cpp
  src/os/os.cpp
  src/align/align.cpp
  src/align/traceback/traceback.cpp
  src/align/kernels/antidiagonal.cpp
  src/align/kernels/interseq.cpp
  src/align/kernels/scalar.cpp
  src/align/kernels/scan.cpp
  src/align/kernels/striped.cpp
  src/runtime/runtime.cpp
  src/output/blast.cpp
  src/output/emboss.cpp
  src/output/exonerate.cpp
  src/output/output.cpp
  src/output/paf.cpp
  src/output/psl.cpp
  src/output/sam.cpp
  src/output/text.cpp
)

target_compile_features(actoralign_core PUBLIC cxx_std_23)
target_link_libraries(actoralign_core PRIVATE hwy CAF::core PkgConfig::HTSLIB)
target_include_directories(actoralign_core PUBLIC src/)

add_executable(actoralign src/cli.cpp)
target_link_libraries(actoralign PRIVATE actoralign_core CLI11::CLI11)
