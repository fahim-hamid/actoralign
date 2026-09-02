cmake_minimum_required(VERSION 3.24)

project(actoralign_benchmark_tools LANGUAGES CXX)

find_package(seqan3 3.4 REQUIRED)

add_executable(seqan-bench seqan.cpp)
target_compile_features(seqan-bench PRIVATE cxx_std_23)
target_link_libraries(seqan-bench PRIVATE seqan3::seqan3)
