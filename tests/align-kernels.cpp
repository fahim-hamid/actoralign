// Differential score/endpoint regressions across every SIMD kernel and mode.
#include <array>
#include <iostream>
#include <random>

#include "align/internal.h"

using namespace actoralign;

void automatic(SequenceView query,
               std::span<const SequenceView> targets,
               const ScoreScheme &scoring,
               AlignmentMode mode,
               Arena &arena,
               std::span<AlignmentScore> output) {
  score_batch(AlignmentKernel::Automatic, query, targets, scoring, mode, arena, output);
}

int main() {
  Arena arena;
  std::mt19937 rng(42);
  using Kernel = decltype(&scalar);
  const Kernel kernels[] = {striped_i16,
                            striped_i32,
                            scan_i16,
                            scan_i32,
                            antidiagonal_i16,
                            antidiagonal_i32,
                            interseq_i16,
                            interseq_i32,
                            automatic};
  const char *names[] = {"striped16",
                         "striped32",
                         "scan16",
                         "scan32",
                         "anti16",
                         "anti32",
                         "inter16",
                         "inter32",
                         "automatic"};
  const ScoreScheme schemes[] = {{2, -3, -5, -1},
                                 {2, -3, -2, -2},
                                 {2, -3, -5, 0},
                                 {2, -3, 0, 0},
                                 {2, -3, -1, -5},
                                 {-1, -2, -3, -1},
                                 {2, 1, -5, -1},
                                 {127, -128, -126, -1},
                                 {127, -128, -125, -1},
                                 {127, -128, -2, -2}};
  unsigned failures[std::size(schemes)][std::size(kernels)] = {};
  unsigned comparisons = 0;
  const auto check = [&](SequenceView query,
                         std::span<const SequenceView> targets,
                         unsigned scheme,
                         AlignmentMode mode) {
    std::vector<AlignmentScore> expected(targets.size()), actual(targets.size());
    scalar(query, targets, schemes[scheme], mode, arena, expected);
    for (unsigned kernel = 0; kernel < std::size(kernels); ++kernel) {
      kernels[kernel](query, targets, schemes[scheme], mode, arena, actual);
      for (usize target = 0; target < targets.size(); ++target) {
        ++comparisons;
        const auto &a = actual[target];
        const auto &e = expected[target];
        if (a.score == e.score && a.query_end == e.query_end && a.target_end == e.target_end) {
          continue;
        }
        if (failures[scheme][kernel]++ == 0) {
          std::cout << "first failure scheme=" << scheme << " kernel=" << names[kernel]
                    << " mode=" << unsigned(mode) << " lengths=" << query.size() << ','
                    << targets[target].size() << " expected=" << e.score << ',' << e.query_end
                    << ',' << e.target_end << " got=" << a.score << ',' << a.query_end << ','
                    << a.target_end << '\n';
        }
      }
    }
  };

  // Keep the seed/iteration order fixed so the report's counts are reproducible.
  for (unsigned scheme = 0; scheme < 7; ++scheme) {
    for (unsigned trial = 0; trial < 180; ++trial) {
      usize length = trial < 5 ? trial : rng() % 100;
      if (trial >= 175) {
        length = 1023 + trial - 175;
      }
      std::vector<Base> query(length);
      for (auto &base : query) {
        base.value = rng() % 15;
      }
      std::vector<std::vector<Base>> storage(5);
      std::vector<SequenceView> targets;
      for (auto &target : storage) {
        target.resize(rng() % 90);
        for (auto &base : target) {
          base.value = rng() % 15;
        }
        targets.push_back(target);
      }
      for (unsigned mode = 0; mode < 5; ++mode) {
        check(query, targets, scheme, AlignmentMode(mode));
      }
    }
  }

  // Exercise actual endpoint coordinates beyond 65535 with i16-safe scores.
  std::vector<Base> long_sequence(65540, iupac_base('N'));
  std::fill(long_sequence.end() - 5, long_sequence.end(), iupac_base('A'));
  const std::vector<Base> short_sequence(5, iupac_base('A'));
  const SequenceView short_target[] = {short_sequence};
  const SequenceView long_target[] = {long_sequence};
  check(long_sequence, short_target, 0, AlignmentMode::Local);
  check(short_sequence, long_target, 0, AlignmentMode::Local);

  // Minimal lazy-F counterexample, also valid for AVX2's lane counts.
  const Base query[] = {iupac_base('T'), iupac_base('A'), iupac_base('A')};
  const Base target[] = {iupac_base('T')};
  const SequenceView target_view[] = {target};
  check(query, target_view, 1, AlignmentMode::Global);

  // Both full native batches and masked suffixes cross endpoint checkpoints.
  // The optimum is at the end, with a tied optimum just before it.
  for (const usize length : {65535, 65536, 65537, 131072, 131073}) {
    std::vector<Base> sequence(length, iupac_base('N'));
    std::fill(sequence.end() - 8, sequence.end(), iupac_base('A'));
    std::vector<SequenceView> batch(interseq_batch_size(true), sequence);
    check(short_sequence, batch, 0, AlignmentMode::Local);
    batch.front() = SequenceView(sequence).first(length - 4);
    batch.back() = {};
    check(short_sequence, batch, 1, AlignmentMode::Local);
  }

  // Exact saturation and the adjacent score must both replay with exact ends.
  std::vector<Base> saturated_query(260, iupac_base('A'));
  saturated_query[129] = iupac_base('C');
  std::vector<Base> saturated_target(259, iupac_base('A'));
  std::vector<SequenceView> saturation_batch(interseq_batch_size(true), saturated_target);
  check(saturated_query, saturation_batch, 7, AlignmentMode::Local);
  check(saturated_query, saturation_batch, 8, AlignmentMode::Local);
  saturated_query.assign(300, iupac_base('A'));
  saturated_target.assign(300, iupac_base('A'));
  saturation_batch.assign(interseq_batch_size(true), saturated_target);
  check(saturated_query, saturation_batch, 9, AlignmentMode::Local);

  // The unified i16 representation crosses physical zero at logical 32768,
  // reaches logical 65535, then must dispatch wider before overflowing. Check
  // direct width entry points as well as public automatic width selection.
  for (const usize length : {258, 516, 517, 771}) {
    std::vector<Base> sequence(length, iupac_base('A'));
    const SequenceView batch[] = {sequence, SequenceView(sequence).first(length / 2), {}};
    const ScoreScheme scoring{static_cast<i8>(length == 771 ? 85 : 127), -128, -5, -1};
    AlignmentScore expected[3], actual[3];
    scalar(sequence, batch, scoring, AlignmentMode::Local, arena, expected);
    for (const auto kernel : {interseq_i16, interseq_i32}) {
      kernel(sequence, batch, scoring, AlignmentMode::Local, arena, actual);
      for (usize lane = 0; lane < 3; ++lane) {
        ++comparisons;
        if (actual[lane].score != expected[lane].score ||
            actual[lane].query_end != expected[lane].query_end ||
            actual[lane].target_end != expected[lane].target_end) {
          std::cout << "unified intersequence score-range failure length=" << length << '\n';
          return 1;
        }
      }
    }
  }

  // Rewarding gaps are unsupported by intersequence: return empty slots,
  // never scalar scores. Empty targets also return empty in global mode.
  for (const ScoreScheme scoring :
       {ScoreScheme{2, -1, -128, -128}, ScoreScheme{2, -1, -5, 1}, ScoreScheme{2, -1, 1, 1}}) {
    std::vector<Base> sequence(257, iupac_base('A'));
    const SequenceView batch[] = {{}, SequenceView(sequence).first(3)};
    for (const auto mode : {AlignmentMode::Local, AlignmentMode::Global}) {
      AlignmentScore expected[2]{};
      if (scoring.gap_open <= 0 && scoring.gap_extend <= 0)
        scalar(sequence, batch, scoring, mode, arena, expected);
      for (const auto kernel : {interseq_i16, interseq_i32}) {
        AlignmentScore actual[] = {{17, 19, 23}, {17, 19, 23}};
        kernel(sequence, batch, scoring, mode, arena, actual);
        for (usize lane = 0; lane < 2; ++lane) {
          ++comparisons;
          if (actual[lane].score != expected[lane].score ||
              actual[lane].query_end != expected[lane].query_end ||
              actual[lane].target_end != expected[lane].target_end) {
            std::cout << "unified intersequence boundary/gap failure\n";
            return 1;
          }
        }
      }
      AlignmentScore dispatched[] = {{17, 19, 23}, {17, 19, 23}};
      score_batch(AlignmentKernel::Interseq, sequence, batch, scoring, mode, arena, dispatched);
      for (usize lane = 0; lane < 2; ++lane) {
        ++comparisons;
        if (dispatched[lane].score != expected[lane].score ||
            dispatched[lane].query_end != expected[lane].query_end ||
            dispatched[lane].target_end != expected[lane].target_end) {
          std::cout << "intersequence dispatch boundary/gap failure\n";
          return 1;
        }
      }
    }
  }

  // Empty inputs clear exactly the requested slots, including reused buffers.
  // Mix empty and live targets so that a skipped target cannot leak a prior score.
  for (const SequenceView sequence : {SequenceView{}, SequenceView(short_sequence)}) {
    const SequenceView batch[] = {{}, short_sequence, {}};
    for (unsigned mode = 0; mode < 5; ++mode) {
      for (usize kernel = 0; kernel <= std::size(kernels); ++kernel) {
        const auto run = kernel == std::size(kernels) ? scalar : kernels[kernel];
        AlignmentScore actual[] = {{17, 19, 23}, {17, 19, 23}, {17, 19, 23}, {17, 19, 23}};
        run(sequence, batch, schemes[0], AlignmentMode(mode), arena, actual);
        for (usize lane = 0; lane < 4; ++lane) {
          const AlignmentScore expected = lane == 3 ? AlignmentScore{17, 19, 23}
                                          : !sequence.empty() && lane == 1
                                              ? AlignmentScore{5, 5, 10}
                                              : AlignmentScore{};
          ++comparisons;
          if (actual[lane].score != expected.score ||
              actual[lane].query_end != expected.query_end ||
              actual[lane].target_end != expected.target_end) {
            std::cout << "empty-result/adjacent-slot failure kernel=" << kernel << '\n';
            return 1;
          }
        }
        const auto saved = std::to_array(actual);
        run(sequence, {}, schemes[0], AlignmentMode(mode), arena, actual);
        for (usize lane = 0; lane < saved.size(); ++lane) {
          if (actual[lane].score != saved[lane].score ||
              actual[lane].query_end != saved[lane].query_end ||
              actual[lane].target_end != saved[lane].target_end) {
            std::cout << "empty batch overwrote output\n";
            return 1;
          }
        }
      }
    }
  }

  // The calibrated AVX2 long-affine selector must preserve public results.
  // A sparse batch also exercises the independent-target selection path.
  std::vector<Base> selector_query(2048, iupac_base('A'));
  std::vector<Base> selector_target(8193, iupac_base('C'));
  std::copy(selector_query.begin(), selector_query.end(), selector_target.end() - 2048);
  const SequenceView selector_targets[] = {selector_target};
  const ScoreScheme selector_scoring{2, -1, -5, -1};
  AlignmentScore expected_selector{}, actual_selector{};
  scalar(selector_query,
         selector_targets,
         selector_scoring,
         AlignmentMode::Local,
         arena,
         std::span(&expected_selector, 1));
  automatic(selector_query,
            selector_targets,
            selector_scoring,
            AlignmentMode::Local,
            arena,
            std::span(&actual_selector, 1));
  ++comparisons;
  if (expected_selector.score != actual_selector.score ||
      expected_selector.query_end != actual_selector.query_end ||
      expected_selector.target_end != actual_selector.target_end) {
    std::cout << "long affine selector failed\n";
    return 1;
  }

  unsigned total_failures = 0;
  for (unsigned scheme = 0; scheme < std::size(schemes); ++scheme) {
    for (unsigned kernel = 0; kernel < std::size(kernels); ++kernel) {
      total_failures += failures[scheme][kernel];
      if (failures[scheme][kernel]) {
        std::cout << "failures scheme=" << scheme << " kernel=" << names[kernel]
                  << " count=" << failures[scheme][kernel] << '\n';
      }
    }
  }
  std::cout << "comparisons=" << comparisons << " failures=" << total_failures << '\n';
  return total_failures == 0 ? 0 : 1;
}
