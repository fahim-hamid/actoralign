# Competitor alignment libraries for the kernel suite. Each one is optional: the suite registers
# only the libraries that were found or fetched. ksw2, SSW and Opal are x86 SSE code.

set(BENCHLIB_SOURCES "")
set(BENCHLIB_LIBRARIES "")
set(BENCHLIB_INCLUDES "")
set(BENCHLIB_DEFINITIONS "")

find_path(PARASAIL_INCLUDE parasail.h)
find_library(PARASAIL_LIBRARY parasail)
if(PARASAIL_INCLUDE AND PARASAIL_LIBRARY)
  list(APPEND BENCHLIB_INCLUDES ${PARASAIL_INCLUDE})
  list(APPEND BENCHLIB_LIBRARIES ${PARASAIL_LIBRARY})
  list(APPEND BENCHLIB_DEFINITIONS HAVE_PARASAIL)
  message(STATUS "Benchmark library: parasail ${PARASAIL_LIBRARY}")
endif()

FetchContent_Declare(wfa2
  GIT_REPOSITORY https://github.com/smarco/WFA2-lib.git
  GIT_TAG 3282f834713cb9767884949143fd0c803acae697
  EXCLUDE_FROM_ALL
)
FetchContent_MakeAvailable(wfa2)
list(APPEND BENCHLIB_LIBRARIES wfa2_static)
list(APPEND BENCHLIB_INCLUDES ${wfa2_SOURCE_DIR})
list(APPEND BENCHLIB_DEFINITIONS HAVE_WFA2)
message(STATUS "Benchmark library: WFA2 ${wfa2_SOURCE_DIR}")

if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64")
  FetchContent_Declare(ksw2
    GIT_REPOSITORY https://github.com/lh3/ksw2.git
    GIT_TAG 289609bd9e5381a13b16239d0a7703f1ff03f9ca
    SOURCE_SUBDIR cmake-skip
  )
  FetchContent_Declare(ssw
    GIT_REPOSITORY https://github.com/mengyao/Complete-Striped-Smith-Waterman-Library.git
    GIT_TAG a66636b79ef36ac178122437053be0d8ef345271
    SOURCE_SUBDIR cmake-skip
  )
  FetchContent_Declare(opal
    GIT_REPOSITORY https://github.com/Martinsos/opal.git
    GIT_TAG f3a954e7e4a5b2ddfebf3e503895572c97ef5b35
    SOURCE_SUBDIR cmake-skip
  )
  FetchContent_MakeAvailable(ksw2 ssw opal)
  list(APPEND BENCHLIB_SOURCES
    ${ksw2_SOURCE_DIR}/ksw2_extz2_sse.c
    ${ssw_SOURCE_DIR}/src/ssw.c
    ${opal_SOURCE_DIR}/src/opal.cpp
  )
  list(APPEND BENCHLIB_INCLUDES ${ksw2_SOURCE_DIR} ${ssw_SOURCE_DIR}/src ${opal_SOURCE_DIR}/src)
  list(APPEND BENCHLIB_DEFINITIONS HAVE_KSW2 HAVE_SSW HAVE_OPAL)
  set_source_files_properties(${ksw2_SOURCE_DIR}/ksw2_extz2_sse.c ${ssw_SOURCE_DIR}/src/ssw.c
    PROPERTIES COMPILE_OPTIONS "-w")
  set_source_files_properties(${opal_SOURCE_DIR}/src/opal.cpp
    PROPERTIES COMPILE_OPTIONS "-w;-include;cstdlib")
  message(STATUS "Benchmark libraries: ksw2, SSW, Opal")
endif()
