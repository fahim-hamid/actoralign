include_guard(GLOBAL)

find_package(Threads REQUIRED)
find_package(ZLIB REQUIRED)

FetchContent_Declare(
  htslib
  URL https://github.com/samtools/htslib/releases/download/1.24/htslib-1.24.tar.bz2
  URL_HASH SHA256=28a8de191381c7a97a35675ceac76fa1ea95e7b678d6a2e9d600a7874e4077de
  DOWNLOAD_EXTRACT_TIMESTAMP TRUE
)
FetchContent_MakeAvailable(htslib)

set(htslib_generated_dir "${htslib_BINARY_DIR}/actoralign-generated")
file(MAKE_DIRECTORY "${htslib_generated_dir}")
configure_file(
  "${CMAKE_CURRENT_LIST_DIR}/htslib/config.h.in"
  "${htslib_generated_dir}/config.h"
)
configure_file(
  "${CMAKE_CURRENT_LIST_DIR}/htslib/config_vars.h.in"
  "${htslib_generated_dir}/config_vars.h"
)
configure_file(
  "${CMAKE_CURRENT_LIST_DIR}/htslib/version.h.in"
  "${htslib_generated_dir}/version.h"
)

set(htslib_sources
  kfunc.c
  kstring.c
  bcf_sr_sort.c
  bgzf.c
  errmod.c
  faidx.c
  header.c
  hfile.c
  hts.c
  hts_expr.c
  hts_os.c
  md5.c
  multipart.c
  probaln.c
  realn.c
  regidx.c
  region.c
  sam.c
  sam_mods.c
  simd.c
  synced_bcf_reader.c
  vcf_sweep.c
  tbx.c
  textutils.c
  thread_pool.c
  vcf.c
  vcfutils.c
  cram/cram_codecs.c
  cram/cram_decode.c
  cram/cram_encode.c
  cram/cram_external.c
  cram/cram_index.c
  cram/cram_io.c
  cram/cram_stats.c
  cram/mFILE.c
  cram/open_trace_file.c
  cram/pooled_alloc.c
  cram/string_alloc.c
  htscodecs/htscodecs/arith_dynamic.c
  htscodecs/htscodecs/fqzcomp_qual.c
  htscodecs/htscodecs/htscodecs.c
  htscodecs/htscodecs/pack.c
  htscodecs/htscodecs/rANS_static4x16pr.c
  htscodecs/htscodecs/rANS_static32x16pr_avx2.c
  htscodecs/htscodecs/rANS_static32x16pr_avx512.c
  htscodecs/htscodecs/rANS_static32x16pr_sse4.c
  htscodecs/htscodecs/rANS_static32x16pr_neon.c
  htscodecs/htscodecs/rANS_static32x16pr.c
  htscodecs/htscodecs/rANS_static.c
  htscodecs/htscodecs/rle.c
  htscodecs/htscodecs/tokenise_name3.c
  htscodecs/htscodecs/utils.c
)
list(TRANSFORM htslib_sources PREPEND "${htslib_SOURCE_DIR}/")

add_library(actoralign_htslib STATIC ${htslib_sources})
add_library(HTSlib::HTSlib ALIAS actoralign_htslib)
target_compile_features(actoralign_htslib PRIVATE c_std_11)
target_compile_definitions(actoralign_htslib PRIVATE VCF_ALLOW_INT64)
target_include_directories(actoralign_htslib
  PUBLIC "${htslib_SOURCE_DIR}"
  PRIVATE
    "${htslib_generated_dir}"
    "${htslib_SOURCE_DIR}/htscodecs"
)
target_link_libraries(actoralign_htslib PUBLIC ZLIB::ZLIB Threads::Threads)
set_target_properties(actoralign_htslib PROPERTIES POSITION_INDEPENDENT_CODE ON)

if(UNIX AND NOT APPLE)
  target_link_libraries(actoralign_htslib PUBLIC m)
endif()

if(WIN32)
  target_link_libraries(actoralign_htslib PUBLIC ws2_32)
endif()
