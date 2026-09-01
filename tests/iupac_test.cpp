#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>

#include "kernels.h"
#include "traceback.h"

using namespace actoralign;

namespace {

constexpr std::array modes{
    AlignmentMode::Local,
    AlignmentMode::Global,
    AlignmentMode::SemiGlobalOverlap,
    AlignmentMode::SemiGlobalQueryFixed,
    AlignmentMode::SemiGlobalTargetFixed,
};

[[noreturn]] void fail(const char *message) {
  std::fprintf(stderr, "%s\n", message);
  std::abort();
}

void check_equal(const char *kernel,
                 AlignmentMode mode,
                 usize query_length,
                 usize target_length,
                 AlignmentScore expected,
                 AlignmentScore actual) {
  if (expected.query_end == actual.query_end && expected.target_end == actual.target_end &&
      expected.score == actual.score) {
    return;
  }
  std::fprintf(stderr,
               "%s mismatch mode=%u q=%zu t=%zu: expected (%u,%u,%d), actual (%u,%u,%d)\n",
               kernel,
               static_cast<unsigned>(mode),
               query_length,
               target_length,
               expected.query_end,
               expected.target_end,
               expected.score,
               actual.query_end,
               actual.target_end,
               actual.score);
  std::abort();
}

void check_kernels(SequenceView query,
                   SequenceView target,
                   const ScoreScheme &scoring,
                   Arena &arena) {
  const std::array<SequenceView, 1> targets{target};
  for (const AlignmentMode mode : modes) {
    std::array<AlignmentScore, 1> expected{};
    std::array<AlignmentScore, 1> actual{};
    scalar(query, targets, scoring, mode, arena, expected);

    striped<i16>(query, targets, scoring, mode, arena, actual);
    check_equal("striped-i16", mode, query.size(), target.size(), expected[0], actual[0]);
    striped<i32>(query, targets, scoring, mode, arena, actual);
    check_equal("striped-i32", mode, query.size(), target.size(), expected[0], actual[0]);
    scan<i16>(query, targets, scoring, mode, arena, actual);
    check_equal("scan-i16", mode, query.size(), target.size(), expected[0], actual[0]);
    scan<i32>(query, targets, scoring, mode, arena, actual);
    check_equal("scan-i32", mode, query.size(), target.size(), expected[0], actual[0]);
    antidiagonal<i16>(query, targets, scoring, mode, arena, actual);
    check_equal("antidiagonal-i16", mode, query.size(), target.size(), expected[0], actual[0]);
    antidiagonal<i32>(query, targets, scoring, mode, arena, actual);
    check_equal("antidiagonal-i32", mode, query.size(), target.size(), expected[0], actual[0]);
    interseq<i16>(query, targets, scoring, mode, arena, actual);
    check_equal("interseq-i16", mode, query.size(), target.size(), expected[0], actual[0]);
    interseq<i32>(query, targets, scoring, mode, arena, actual);
    check_equal("interseq-i32", mode, query.size(), target.size(), expected[0], actual[0]);
  }
}

std::vector<Base> patterned_sequence(usize length, usize offset) {
  std::vector<Base> sequence(length);
  for (usize index = 0; index < length; ++index) {
    sequence[index] = Base{static_cast<u8>((index + offset) % 15)};
  }
  return sequence;
}

void check_traceback(Base query,
                     Base target,
                     i32 expected_score,
                     CigarKind expected_kind,
                     const ScoreScheme &scoring,
                     Arena &arena) {
  const std::array query_sequence{query};
  const std::array target_sequence{target};
  const std::array<SequenceView, 1> targets{SequenceView{target_sequence}};
  std::array<AlignmentScore, 1> endpoint{};
  scalar(query_sequence, targets, scoring, AlignmentMode::Global, arena, endpoint);
  if (endpoint[0].score != expected_score) {
    fail("unexpected scalar score in traceback test");
  }

  Alignment alignment{};
  CigarSequence cigar;
  if (!traceback(query_sequence,
                 target_sequence,
                 endpoint[0],
                 scoring,
                 AlignmentMode::Global,
                 arena,
                 alignment,
                 cigar)) {
    fail("traceback failed");
  }
  if (cigar.ops.size() != 1 || cigar.ops[0].length != 1 || cigar.ops[0].kind != expected_kind) {
    fail("unexpected IUPAC CIGAR operation");
  }
}

} // namespace

int main() {
  constexpr std::string_view codes = "NACMGRSVTWYHKDB";
  for (usize index = 0; index < codes.size(); ++index) {
    const Base upper = iupac_base(static_cast<unsigned char>(codes[index]));
    const Base lower = iupac_base(static_cast<unsigned char>(codes[index] | 0x20));
    if (upper.value != index || lower.value != index || iupac_character(upper) != codes[index]) {
      fail("IUPAC character encoding failed");
    }
  }
  if (iupac_base('U').value != iupac_base('T').value ||
      iupac_base('u').value != iupac_base('t').value) {
    fail("uracil was not normalized to thymine");
  }

  const ScoreScheme scoring = *ScoreScheme::make(2, -1, -3, -1);
  for (u8 query = 0; query < 15; ++query) {
    for (u8 target = 0; target < 15; ++target) {
      const bool compatible = (query & target) != 0;
      const i8 expected = compatible ? scoring.match() : scoring.mismatch();
      if (scoring.score(Base{query}, Base{target}) != expected) {
        fail("IUPAC scalar substitution score failed");
      }
    }
  }

  Arena arena;
  for (u8 query = 0; query < 15; ++query) {
    for (u8 target = 0; target < 15; ++target) {
      const std::array query_sequence{Base{query}};
      const std::array target_sequence{Base{target}};
      check_kernels(query_sequence, target_sequence, scoring, arena);
    }
  }

  for (const usize query_length : {usize{3},
                                   usize{4},
                                   usize{7},
                                   usize{8},
                                   usize{9},
                                   usize{15},
                                   usize{16},
                                   usize{17},
                                   usize{31},
                                   usize{32},
                                   usize{33}}) {
    for (const usize target_length :
         {usize{0}, usize{3}, usize{7}, usize{15}, usize{16}, usize{17}}) {
      const auto query = patterned_sequence(query_length, query_length % 15);
      const auto target = patterned_sequence(target_length, (target_length + 5) % 15);
      check_kernels(query, target, scoring, arena);
    }
  }

  check_traceback(
      iupac_base('R'), iupac_base('A'), scoring.match(), CigarKind::Mismatch, scoring, arena);
  check_traceback(
      iupac_base('U'), iupac_base('T'), scoring.match(), CigarKind::Match, scoring, arena);
  check_traceback(
      iupac_base('N'), iupac_base('N'), scoring.mismatch(), CigarKind::Mismatch, scoring, arena);

  if (arena.used() != 0) {
    fail("arena frame did not rewind");
  }
}
