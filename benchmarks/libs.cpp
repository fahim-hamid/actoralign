#include <cstring>
#include <string>
#include <vector>

#include "bench.h"

#ifdef HAVE_PARASAIL
#include <parasail.h>
#endif
#ifdef HAVE_KSW2
#include <ksw2.h>
#endif
#ifdef HAVE_SSW
#include <ssw.h>
#endif
#ifdef HAVE_OPAL
#include <opal.h>
#endif
#ifdef HAVE_WFA2
extern "C" {
#include <wavefront/wavefront_align.h>
}
#endif

namespace actoralign {

constexpr usize ALPHABET = 15;
constexpr const char *ALPHABET_CHARS = "NACMGRSVTWYHKDB";

// Scores for base indices i and j under ActorAlign's rule: masks intersect means match.
template <class Int>
static std::vector<Int> matrix_for(Scoring scoring) {
  std::vector<Int> matrix(ALPHABET * ALPHABET);
  for (usize row = 0; row < ALPHABET; ++row)
    for (usize column = 0; column < ALPHABET; ++column)
      matrix[row * ALPHABET + column] =
          base_compatible(Base{static_cast<u8>(row)}, Base{static_cast<u8>(column)})
              ? scoring.match
              : scoring.mismatch;
  return matrix;
}

static const u8 *indices(Seq seq) {
  return reinterpret_cast<const u8 *>(seq.data());
}

// Gap of length k scores open + (k - 1) * extend in ActorAlign; libraries charging the open
// penalty on the first gap symbol take these two positive numbers directly.
static int gap_open_first(Scoring scoring) {
  return -scoring.gap_open;
}

static int gap_extend_of(Scoring scoring) {
  return -scoring.gap_extend;
}

#ifdef HAVE_PARASAIL
struct ParasailNames {
  const char *local;
  const char *global;
  const char *overlap;
  const char *query_fixed;
  const char *target_fixed;
};

static std::string parasail_name(const ParasailNames &names, Mode mode, bool wide) {
  const char *base = mode == Mode::Local        ? names.local
                     : mode == Mode::Global     ? names.global
                     : mode == Mode::Overlap    ? names.overlap
                     : mode == Mode::QueryFixed ? names.query_fixed
                                                : names.target_fixed;
  return std::string(base) + (wide ? "_32" : "_16");
}

static void parasail_score(const ParasailNames &names,
                           bool profile,
                           Seq query,
                           Seqs targets,
                           Scoring scoring,
                           Mode mode,
                           std::vector<i32> *scores) {
  static thread_local parasail_matrix_t *matrix = nullptr;
  static thread_local Scoring matrix_scoring{};
  if (!matrix || std::memcmp(&matrix_scoring, &scoring, sizeof scoring) != 0) {
    if (matrix)
      parasail_matrix_free(matrix);
    matrix = parasail_matrix_create(ALPHABET_CHARS, scoring.match, scoring.mismatch);
    const std::vector<int> values = matrix_for<int>(scoring);
    for (usize row = 0; row < ALPHABET; ++row)
      for (usize column = 0; column < ALPHABET; ++column)
        parasail_matrix_set_value(matrix, row, column, values[row * ALPHABET + column]);
    matrix_scoring = scoring;
  }
  std::string query_text(query.size(), ' ');
  for (usize index = 0; index < query.size(); ++index)
    query_text[index] = ALPHABET_CHARS[query[index].value];
  std::string target_text;
  const int open = gap_open_first(scoring);
  const int extend = gap_extend_of(scoring);
  scores->resize(targets.size());
  for (int wide = 0; wide < 2; ++wide) {
    const std::string name = parasail_name(names, mode, wide);
    parasail_profile_t *prof = nullptr;
    parasail_pfunction_t *pfunction = nullptr;
    parasail_function_t *function = nullptr;
    if (profile) {
      pfunction = parasail_lookup_pfunction(name.c_str());
      if (!pfunction)
        fatal("parasail has no function {}", name);
      prof = wide ? parasail_profile_create_32(query_text.data(), query_text.size(), matrix)
                  : parasail_profile_create_16(query_text.data(), query_text.size(), matrix);
    } else {
      function = parasail_lookup_function(name.c_str());
      if (!function)
        fatal("parasail has no function {}", name);
    }
    bool saturated = false;
    for (usize index = 0; index < targets.size(); ++index) {
      target_text.resize(targets[index].size());
      for (usize position = 0; position < targets[index].size(); ++position)
        target_text[position] = ALPHABET_CHARS[targets[index][position].value];
      parasail_result_t *result =
          profile ? pfunction(prof, target_text.data(), target_text.size(), open, extend)
                  : function(query_text.data(),
                             query_text.size(),
                             target_text.data(),
                             target_text.size(),
                             open,
                             extend,
                             matrix);
      saturated = parasail_result_is_saturated(result);
      (*scores)[index] = saturated ? INT32_MIN : parasail_result_get_score(result);
      parasail_result_free(result);
      if (saturated)
        break;
    }
    if (prof)
      parasail_profile_free(prof);
    if (!saturated)
      return;
  }
}

// parasail 2.6.2 has no sg_qb_qe/sg_db_de functions; sg_dx frees the target ends (whole query
// aligned) and sg_qx frees the query ends. The diag functions return invalid scores with this
// matrix and are not used.
static void parasail_striped(Seq q, Seqs t, Scoring s, Mode m, std::vector<i32> *out) {
  static const ParasailNames names{"sw_striped_profile",
                                   "nw_striped_profile",
                                   "sg_striped_profile",
                                   "sg_dx_striped_profile",
                                   "sg_qx_striped_profile"};
  parasail_score(names, true, q, t, s, m, out);
}

static void parasail_scan(Seq q, Seqs t, Scoring s, Mode m, std::vector<i32> *out) {
  static const ParasailNames names{"sw_scan_profile",
                                   "nw_scan_profile",
                                   "sg_scan_profile",
                                   "sg_dx_scan_profile",
                                   "sg_qx_scan_profile"};
  parasail_score(names, true, q, t, s, m, out);
}
#endif

#ifdef HAVE_KSW2
// ksw2's fast path reads mat[0] as the match score and mat[1] as the mismatch score, so it
// takes the usual 2-bit alphabet with N as the fifth symbol (every input here is ACGT only).
static void ksw2_score(Seq query, Seqs targets, Scoring scoring, Mode, std::vector<i32> *scores) {
  i8 matrix[25];
  for (int row = 0; row < 5; ++row)
    for (int column = 0; column < 5; ++column)
      matrix[row * 5 + column] = row == column && row < 4 ? scoring.match : scoring.mismatch;
  auto encode = [](Seq seq) {
    std::vector<u8> codes(seq.size());
    for (usize index = 0; index < seq.size(); ++index) {
      const u8 value = seq[index].value;
      codes[index] = value == 1 ? 0 : value == 2 ? 1 : value == 4 ? 2 : value == 8 ? 3 : 4;
    }
    return codes;
  };
  const std::vector<u8> query_codes = encode(query);
  const i8 q = static_cast<i8>(gap_open_first(scoring) - gap_extend_of(scoring));
  const i8 e = static_cast<i8>(gap_extend_of(scoring));
  scores->resize(targets.size());
  for (usize index = 0; index < targets.size(); ++index) {
    const std::vector<u8> target_codes = encode(targets[index]);
    ksw_extz_t ez;
    std::memset(&ez, 0, sizeof ez);
    ksw_extz2_sse(nullptr,
                  static_cast<int>(query_codes.size()),
                  query_codes.data(),
                  static_cast<int>(target_codes.size()),
                  target_codes.data(),
                  5,
                  matrix,
                  q,
                  e,
                  -1,
                  -1,
                  0,
                  KSW_EZ_SCORE_ONLY,
                  &ez);
    (*scores)[index] = ez.score;
  }
}
#endif

#ifdef HAVE_SSW
static void ssw_score(Seq query, Seqs targets, Scoring scoring, Mode, std::vector<i32> *scores) {
  const std::vector<i8> matrix = matrix_for<i8>(scoring);
  s_profile *profile = ssw_init(reinterpret_cast<const int8_t *>(query.data()),
                                static_cast<int32_t>(query.size()),
                                matrix.data(),
                                static_cast<int32_t>(ALPHABET),
                                2);
  const u8 open = static_cast<u8>(gap_open_first(scoring));
  const u8 extend = static_cast<u8>(gap_extend_of(scoring));
  const int32_t mask = std::max<int32_t>(15, static_cast<int32_t>(query.size() / 2));
  scores->resize(targets.size());
  for (usize index = 0; index < targets.size(); ++index) {
    s_align *result = ssw_align(profile,
                                reinterpret_cast<const int8_t *>(targets[index].data()),
                                static_cast<int32_t>(targets[index].size()),
                                open,
                                extend,
                                0,
                                0,
                                0,
                                mask);
    (*scores)[index] = result->score1;
    align_destroy(result);
  }
  init_destroy(profile);
}
#endif

#ifdef HAVE_OPAL
static void opal_score(
    Seq query, Seqs targets, Scoring scoring, Mode mode, std::vector<i32> *scores) {
  const std::vector<int> matrix = matrix_for<int>(scoring);
  std::vector<unsigned char *> database(targets.size());
  std::vector<int> lengths(targets.size());
  std::vector<OpalSearchResult> results(targets.size());
  std::vector<OpalSearchResult *> result_pointers(targets.size());
  for (usize index = 0; index < targets.size(); ++index) {
    database[index] = const_cast<unsigned char *>(indices(targets[index]));
    lengths[index] = static_cast<int>(targets[index].size());
    opalInitSearchResult(&results[index]);
    result_pointers[index] = &results[index];
  }
  const int opal_mode = mode == Mode::Local     ? OPAL_MODE_SW
                        : mode == Mode::Global  ? OPAL_MODE_NW
                        : mode == Mode::Overlap ? OPAL_MODE_OV
                                                : OPAL_MODE_HW;
  opalSearchDatabase(const_cast<unsigned char *>(indices(query)),
                     static_cast<int>(query.size()),
                     database.data(),
                     static_cast<int>(targets.size()),
                     lengths.data(),
                     gap_open_first(scoring),
                     gap_extend_of(scoring),
                     const_cast<int *>(matrix.data()),
                     static_cast<int>(ALPHABET),
                     result_pointers.data(),
                     OPAL_SEARCH_SCORE,
                     opal_mode,
                     OPAL_OVERFLOW_SIMPLE);
  scores->resize(targets.size());
  for (usize index = 0; index < targets.size(); ++index)
    (*scores)[index] = results[index].scoreSet ? results[index].score : INT32_MIN;
}
#endif

#ifdef HAVE_WFA2
// WFA minimises a cost with match 0. For global alignment the ActorAlign score is
// (n + m) - cost when mismatch costs 3 and a gap of k symbols costs 3k (linear) or 4 + 2k (affine).
static void wfa2_score(Seq query, Seqs targets, Scoring scoring, Mode, std::vector<i32> *scores) {
  wavefront_aligner_attr_t attributes = wavefront_aligner_attr_default;
  attributes.alignment_scope = compute_score;
  attributes.heuristic.strategy = wf_heuristic_none;
  if (scoring_linear(scoring)) {
    attributes.distance_metric = gap_linear;
    attributes.linear_penalties = {.match = 0, .mismatch = 3, .indel = 3};
  } else {
    attributes.distance_metric = gap_affine;
    attributes.affine_penalties = {.match = 0, .mismatch = 3, .gap_opening = 4, .gap_extension = 2};
  }
  wavefront_aligner_t *aligner = wavefront_aligner_new(&attributes);
  std::string pattern(query.size(), ' ');
  for (usize index = 0; index < query.size(); ++index)
    pattern[index] = ALPHABET_CHARS[query[index].value];
  std::string text;
  scores->resize(targets.size());
  for (usize index = 0; index < targets.size(); ++index) {
    text.resize(targets[index].size());
    for (usize position = 0; position < targets[index].size(); ++position)
      text[position] = ALPHABET_CHARS[targets[index][position].value];
    wavefront_align(aligner, pattern.data(), pattern.size(), text.data(), text.size());
    (*scores)[index] =
        static_cast<i32>(query.size() + targets[index].size()) + aligner->cigar->score;
  }
  wavefront_aligner_delete(aligner);
}
#endif

std::vector<LibKernel> lib_kernels() {
  std::vector<LibKernel> libs;
  const u32 all_modes = mode_bit(Mode::Local) | mode_bit(Mode::Global) | mode_bit(Mode::Overlap) |
                        mode_bit(Mode::QueryFixed) | mode_bit(Mode::TargetFixed);
  // Farrar's lazy-F early exit in parasail's striped functions and in SSW is inexact when the
  // gap open and extend penalties are equal (parasail's own reference and its trace variants
  // disagree with them), so those two run affine gaps only.
#ifdef HAVE_PARASAIL
  libs.push_back({"parasail-striped", all_modes, false, true, parasail_striped});
  libs.push_back({"parasail-scan", all_modes, true, true, parasail_scan});
#endif
#ifdef HAVE_KSW2
  libs.push_back({"ksw2", mode_bit(Mode::Global), true, true, ksw2_score});
#endif
#ifdef HAVE_SSW
  libs.push_back({"ssw", mode_bit(Mode::Local), false, true, ssw_score});
#endif
#ifdef HAVE_OPAL
  libs.push_back({"opal",
                  mode_bit(Mode::Local) | mode_bit(Mode::Global) | mode_bit(Mode::Overlap) |
                      mode_bit(Mode::QueryFixed),
                  true,
                  true,
                  opal_score});
#endif
#ifdef HAVE_WFA2
  libs.push_back({"wfa2", mode_bit(Mode::Global), true, true, wfa2_score});
#endif
  (void)all_modes;
  return libs;
}

} // namespace actoralign
