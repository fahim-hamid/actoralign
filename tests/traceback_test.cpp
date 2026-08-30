#include "kernels.h"
#include "traceback.h"

#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>

using namespace actoralign;

namespace {

std::vector<Base> sequence(usize length, u32 seed) {
  std::vector<Base> result(length);
  for (Base &base : result) {
    seed = seed * 1664525U + 1013904223U;
    base.val = static_cast<u8>((seed >> 24) & 3U);
  }
  return result;
}

[[noreturn]] void fail(const char *message, AlignmentMode mode, usize query,
                       usize target) {
  std::fprintf(stderr, "%s mode=%u query=%zu target=%zu\n", message,
               static_cast<unsigned>(mode), query, target);
  std::abort();
}

void validate(Sequence query, Sequence target, AlignmentScore endpoint,
              const ScoreScheme &scoring, AlignmentMode mode,
              const Alignment &alignment, const CigarSequence &cigar) {
  if (alignment.query_end != endpoint.query_end ||
      alignment.target_end != endpoint.target_end ||
      alignment.score != endpoint.score ||
      alignment.query_begin > alignment.query_end ||
      alignment.target_begin > alignment.target_end ||
      alignment.cigar_offset != 0 ||
      alignment.cigar_count != cigar.ops.size()) {
    fail("invalid alignment coordinates", mode, query.size(), target.size());
  }

  usize query_position = alignment.query_begin;
  usize target_position = alignment.target_begin;
  i64 score = 0;
  for (const CigarOp operation : cigar.ops) {
    if (operation.length == 0) {
      fail("zero-length CIGAR operation", mode, query.size(), target.size());
    }
    switch (operation.kind) {
    case CigarKind::Match:
    case CigarKind::Mismatch:
      for (u32 index = 0; index < operation.length; ++index) {
        if (query_position >= query.size() ||
            target_position >= target.size()) {
          fail("diagonal CIGAR overrun", mode, query.size(), target.size());
        }
        const bool equal =
            query[query_position].val == target[target_position].val;
        if (equal != (operation.kind == CigarKind::Match)) {
          fail("incorrect match CIGAR kind", mode, query.size(), target.size());
        }
        score += scoring.score(query[query_position], target[target_position]);
        ++query_position;
        ++target_position;
      }
      break;
    case CigarKind::Insertion:
      query_position += operation.length;
      score += scoring.gap_open();
      score += static_cast<i64>(operation.length - 1) * scoring.gap_extend();
      break;
    case CigarKind::Deletion:
      target_position += operation.length;
      score += scoring.gap_open();
      score += static_cast<i64>(operation.length - 1) * scoring.gap_extend();
      break;
    }
  }
  if (query_position != alignment.query_end ||
      target_position != alignment.target_end || score != endpoint.score) {
    fail("CIGAR does not reproduce endpoint", mode, query.size(),
         target.size());
  }

  switch (mode) {
  case AlignmentMode::Local:
    break;
  case AlignmentMode::Global:
    if (alignment.query_begin != 0 || alignment.target_begin != 0) {
      fail("global traceback has free start", mode, query.size(),
           target.size());
    }
    break;
  case AlignmentMode::SemiGlobalOverlap:
    if (alignment.query_begin != 0 && alignment.target_begin != 0) {
      fail("overlap traceback does not start on boundary", mode, query.size(),
           target.size());
    }
    break;
  case AlignmentMode::SemiGlobalQueryFixed:
    if (alignment.query_begin != 0) {
      fail("query-fixed traceback does not consume query", mode, query.size(),
           target.size());
    }
    break;
  case AlignmentMode::SemiGlobalTargetFixed:
    if (alignment.target_begin != 0) {
      fail("target-fixed traceback does not consume target", mode, query.size(),
           target.size());
    }
    break;
  }
}

}

int main() {
  const std::array modes{
      AlignmentMode::Local,
      AlignmentMode::Global,
      AlignmentMode::SemiGlobalOverlap,
      AlignmentMode::SemiGlobalQueryFixed,
      AlignmentMode::SemiGlobalTargetFixed,
  };
  const std::array schemes{
      *ScoreScheme::make(2, -1, -3, -1),
      *ScoreScheme::simple_linear(2, -1, -2),
      *ScoreScheme::make(3, -4, 0, 0),
      *ScoreScheme::make(-1, -2, -2, -1),
  };
  Arena arena;
  for (usize query_length = 0; query_length <= 31; ++query_length) {
    for (usize target_length = 0; target_length <= 31; ++target_length) {
      for (u32 seed = 0; seed < 8; ++seed) {
        const auto query = sequence(query_length, 101U + seed * 17U);
        const auto target = sequence(target_length, 701U + seed * 29U);
        const std::array<Sequence, 1> targets{Sequence{target}};
        for (const ScoreScheme &scoring : schemes) {
          for (const AlignmentMode mode : modes) {
            std::array<AlignmentScore, 1> endpoints{};
            scalar(query, targets, scoring, endpoints, mode, arena);
            Alignment alignment{};
            CigarSequence cigar;
            if (!traceback(query, target, endpoints[0], scoring, mode, arena,
                           alignment, cigar)) {
              fail("traceback failed", mode, query_length, target_length);
            }
            validate(query, target, endpoints[0], scoring, mode, alignment,
                     cigar);
          }
        }
      }
    }
  }

  const auto long_query = sequence(17, 1234);
  const auto long_target = sequence(93, 5678);
  const std::array<Sequence, 1> long_targets{Sequence{long_target}};
  const ScoreScheme scoring = *ScoreScheme::make(2, -1, -3, -1);
  for (const AlignmentMode mode : modes) {
    std::array<AlignmentScore, 1> endpoints{};
    scalar(long_query, long_targets, scoring, endpoints, mode, arena);
    Alignment alignment{};
    CigarSequence cigar;
    if (!traceback(long_query, long_target, endpoints[0], scoring, mode, arena,
                   alignment, cigar)) {
      fail("adaptive traceback failed", mode, long_query.size(),
           long_target.size());
    }
    validate(long_query, long_target, endpoints[0], scoring, mode, alignment,
             cigar);
  }

  const std::vector<Base> drift_query(96, Base{0});
  std::vector<Base> drift_target(32, Base{1});
  drift_target.insert(drift_target.end(), 64, Base{0});
  const std::array<Sequence, 1> drift_targets{Sequence{drift_target}};
  std::array<AlignmentScore, 1> drift_endpoint{};
  const ScoreScheme drift_scoring = *ScoreScheme::make(2, -10, -3, -1);
  scalar(drift_query, drift_targets, drift_scoring, drift_endpoint,
         AlignmentMode::Global, arena);
  Alignment drift_alignment{};
  CigarSequence drift_cigar;
  if (!traceback(drift_query, drift_target, drift_endpoint[0], drift_scoring,
                 AlignmentMode::Global, arena, drift_alignment, drift_cigar)) {
    fail("adaptive traceback failed", AlignmentMode::Global, drift_query.size(),
         drift_target.size());
  }
  validate(drift_query, drift_target, drift_endpoint[0], drift_scoring,
           AlignmentMode::Global, drift_alignment, drift_cigar);

  const ScoreScheme high_scoring = *ScoreScheme::make(127, -1, -3, -1);
  std::vector<Base> high_query(300, Base{0});
  std::vector<Base> high_target(300, Base{0});
  const AlignmentScore high_endpoint{300, 300, 38100};
  for (const AlignmentMode mode : modes) {
    Alignment high_alignment{};
    CigarSequence high_cigar;
    if (!traceback(high_query, high_target, high_endpoint, high_scoring, mode,
                   arena, high_alignment, high_cigar)) {
      fail("score-width selection failed", mode, high_query.size(),
           high_target.size());
    }
    validate(high_query, high_target, high_endpoint, high_scoring, mode,
             high_alignment, high_cigar);
  }

  Alignment invalid_alignment{};
  CigarSequence invalid_cigar;
  const AlignmentScore invalid_endpoint{31, 31, 12345};
  const auto invalid_query = sequence(31, 17);
  const auto invalid_target = sequence(31, 29);
  if (traceback(invalid_query, invalid_target, invalid_endpoint, scoring,
                AlignmentMode::Global, arena, invalid_alignment,
                invalid_cigar)) {
    fail("invalid endpoint accepted", AlignmentMode::Global,
         invalid_query.size(), invalid_target.size());
  }
}
