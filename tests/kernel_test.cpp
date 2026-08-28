#include "kernels.h"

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

void check_equal(const char *kernel, AlignmentMode mode, usize query_length,
                 usize target_length, const ScoreScheme &scoring,
                 AlignmentScore expected, AlignmentScore actual) {
  if (expected.query_end == actual.query_end &&
      expected.target_end == actual.target_end &&
      expected.score == actual.score) {
    return;
  }
  std::fprintf(stderr,
               "%s mismatch mode=%u q=%zu t=%zu: expected (%u,%u,%d), "
               "actual (%u,%u,%d)\n",
               kernel, static_cast<unsigned>(mode), query_length, target_length,
               expected.query_end, expected.target_end, expected.score,
               actual.query_end, actual.target_end, actual.score);
  std::fprintf(stderr, "scores match=%d mismatch=%d open=%d extend=%d\n",
               scoring.match(), scoring.mismatch(), scoring.gap_open(),
               scoring.gap_extend());
  std::abort();
}

} // namespace

int main() {
  if (ScoreScheme::make(2, -1, 1, -1) || ScoreScheme::make(2, -1, -1, 1)) {
    std::fprintf(stderr, "positive gap score was accepted\n");
    return 1;
  }
  const std::array modes{
      AlignmentMode::Local,
      AlignmentMode::Global,
      AlignmentMode::SemiGlobalOverlap,
      AlignmentMode::SemiGlobalQueryFixed,
      AlignmentMode::SemiGlobalTargetFixed,
  };
  const std::array schemes{
      *ScoreScheme::make(2, -1, -3, -1),
      *ScoreScheme::make(3, -4, 0, 0),
      *ScoreScheme::make(-1, -2, -2, -1),
  };
  Arena arena;

  for (usize query_length = 0; query_length <= 19; ++query_length) {
    const auto query_storage = sequence(query_length, 17U + query_length);
    const Sequence query = query_storage;
    for (usize target_length = 0; target_length <= 19; ++target_length) {
      const auto target_storage = sequence(target_length, 91U + target_length);
      const std::array<Sequence, 1> targets{Sequence{target_storage}};
      for (const ScoreScheme &scoring : schemes) {
        for (const AlignmentMode mode : modes) {
          std::array<AlignmentScore, 1> expected{};
          std::array<AlignmentScore, 1> actual{};
          scalar(query, targets, scoring, expected, mode, arena);

          striped<i16>(query, targets, scoring, actual, mode, arena);
          check_equal("striped-i16", mode, query_length, target_length, scoring,
                      expected[0], actual[0]);
          striped<i32>(query, targets, scoring, actual, mode, arena);
          check_equal("striped-i32", mode, query_length, target_length, scoring,
                      expected[0], actual[0]);

          scan<i16>(query, targets, scoring, actual, mode, arena);
          check_equal("scan-i16", mode, query_length, target_length, scoring,
                      expected[0], actual[0]);
          scan<i32>(query, targets, scoring, actual, mode, arena);
          check_equal("scan-i32", mode, query_length, target_length, scoring,
                      expected[0], actual[0]);

          antidiagonal<i16>(query, targets, scoring, actual, mode, arena);
          check_equal("antidiagonal-i16", mode, query_length, target_length,
                      scoring, expected[0], actual[0]);
          antidiagonal<i32>(query, targets, scoring, actual, mode, arena);
          check_equal("antidiagonal-i32", mode, query_length, target_length,
                      scoring, expected[0], actual[0]);

          interseq<i16>(query, targets, scoring, actual, mode, arena);
          check_equal("interseq-i16", mode, query_length, target_length,
                      scoring, expected[0], actual[0]);
          interseq<i32>(query, targets, scoring, actual, mode, arena);
          check_equal("interseq-i32", mode, query_length, target_length,
                      scoring, expected[0], actual[0]);
        }
      }
    }
  }

  // Exercise striped padding shapes and multi-segment correction paths. These
  // lengths deliberately cross the native lane counts on both NEON and AVX2.
  for (u32 seed = 0; seed < 96; ++seed) {
    const usize query_length = 1 + (seed * 37U) % 137U;
    const usize target_length = 1 + (seed * 53U) % 89U;
    const auto query_storage = sequence(query_length, 7001U + seed);
    const auto target_storage = sequence(target_length, 9001U + seed);
    const std::array<Sequence, 1> targets{Sequence{target_storage}};
    for (const ScoreScheme &scoring : schemes) {
      for (const AlignmentMode mode : modes) {
        std::array<AlignmentScore, 1> expected{};
        std::array<AlignmentScore, 1> actual{};
        scalar(query_storage, targets, scoring, expected, mode, arena);
        striped<i16>(query_storage, targets, scoring, actual, mode, arena);
        check_equal("striped-fuzz-i16", mode, query_length, target_length,
                    scoring, expected[0], actual[0]);
        striped<i32>(query_storage, targets, scoring, actual, mode, arena);
        check_equal("striped-fuzz-i32", mode, query_length, target_length,
                    scoring, expected[0], actual[0]);
      }
    }
  }

  const ScoreScheme scoring = *ScoreScheme::make(2, -1, -3, -1);
  const ScoreScheme linear_scoring = *ScoreScheme::simple_linear(2, -1, -2);
  const std::array block_schemes{scoring, linear_scoring};
  for (const usize query_length : {usize{1023}, usize{1024}, usize{1025}}) {
    const auto query_storage = sequence(query_length, 771U);
    const auto target_storage = sequence(7, 991U);
    const std::array<Sequence, 1> targets{Sequence{target_storage}};
    for (const ScoreScheme &block_scoring : block_schemes) {
      for (const AlignmentMode mode : modes) {
        std::array<AlignmentScore, 1> expected{};
        std::array<AlignmentScore, 1> actual{};
        scalar(query_storage, targets, block_scoring, expected, mode, arena);
        scan<i32>(query_storage, targets, block_scoring, actual, mode, arena);
        check_equal("scan-block-i32", mode, query_length,
                    target_storage.size(), block_scoring, expected[0],
                    actual[0]);
      }
    }
  }

  const auto query_storage = sequence(23, 1234U);
  std::vector<std::vector<Base>> target_storage;
  std::vector<Sequence> targets;
  for (usize index = 0; index < 31; ++index) {
    target_storage.push_back(sequence(index % 17, 4000U + index));
  }
  for (const auto &target : target_storage) {
    targets.emplace_back(target);
  }
  for (const ScoreScheme &batch_scoring : block_schemes) {
    for (const AlignmentMode mode : modes) {
      std::vector<AlignmentScore> expected(targets.size());
      std::vector<AlignmentScore> actual(targets.size());
      scalar(query_storage, targets, batch_scoring, expected, mode, arena);
      const auto check_batch = [&](const char *kernel) {
        for (usize index = 0; index < targets.size(); ++index) {
          check_equal(kernel, mode, query_storage.size(), targets[index].size(),
                      batch_scoring, expected[index], actual[index]);
        }
      };

      interseq<i16>(query_storage, targets, batch_scoring, actual, mode, arena);
      check_batch("interseq-batch-i16");
      interseq<i32>(query_storage, targets, batch_scoring, actual, mode, arena);
      check_batch("interseq-batch-i32");
      scan<i16>(query_storage, targets, batch_scoring, actual, mode, arena);
      check_batch("scan-batch-i16");
      scan<i32>(query_storage, targets, batch_scoring, actual, mode, arena);
      check_batch("scan-batch-i32");
      antidiagonal<i16>(query_storage, targets, batch_scoring, actual, mode,
                        arena);
      check_batch("antidiagonal-batch-i16");
      antidiagonal<i32>(query_storage, targets, batch_scoring, actual, mode,
                        arena);
      check_batch("antidiagonal-batch-i32");
    }
  }

  const std::array<Base, 1> one_base{Base{0}};
  const std::array<Sequence, 1> one_target{Sequence{one_base}};
  const ScoreScheme negative = *ScoreScheme::make(-1, -2, -2, -1);
  std::array<AlignmentScore, 1> empty_overlap{};
  scalar(one_base, one_target, negative, empty_overlap,
         AlignmentMode::SemiGlobalOverlap, arena);
  if (empty_overlap[0].score != 0 || empty_overlap[0].query_end != 0 ||
      empty_overlap[0].target_end != 1) {
    std::fprintf(stderr, "overlap did not permit the expected empty result\n");
    return 1;
  }

  if (arena.used() != 0 || arena.peak_used() == 0 || arena.committed() == 0) {
    std::fprintf(stderr, "arena frame or usage accounting failed\n");
    return 1;
  }
}
