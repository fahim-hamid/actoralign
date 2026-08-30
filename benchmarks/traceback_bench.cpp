#include "kernels.h"
#include "traceback.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <string_view>
#include <vector>

namespace {
using namespace actoralign;
using Clock = std::chrono::steady_clock;

volatile u64 benchmark_sink = 0;

struct Data {
  std::vector<Base> query;
  std::vector<Base> target;
};

Data make_data(usize length) {
  Data data;
  data.query.resize(length);
  data.target.resize(length);
  u64 random = 0x9e3779b97f4a7c15ULL;
  const auto next = [&] {
    random ^= random >> 12;
    random ^= random << 25;
    random ^= random >> 27;
    return random * 0x2545f4914f6cdd1dULL;
  };
  for (usize index = 0; index < length; ++index) {
    data.query[index].val = static_cast<u8>(next() >> 62);
    data.target[index] = data.query[index];
    if (next() % 100 < 10) {
      data.target[index].val =
          static_cast<u8>((data.target[index].val + 1 + next() % 3) & 3U);
    }
  }
  return data;
}

template <class Function>
double median_time(Function &&function, double minimum_seconds) {
  std::array<double, 5> samples;
  for (double &sample : samples) {
    function();
    usize iterations = 1;
    double elapsed = 0.0;
    do {
      const auto begin = Clock::now();
      for (usize iteration = 0; iteration < iterations; ++iteration) {
        function();
      }
      elapsed = std::chrono::duration<double>(Clock::now() - begin).count();
      if (elapsed < minimum_seconds) {
        iterations *= 2;
      }
    } while (elapsed < minimum_seconds);
    sample = elapsed / static_cast<double>(iterations);
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

void consume(AlignmentScore endpoint) {
  benchmark_sink ^= endpoint.query_end;
  benchmark_sink ^= static_cast<u64>(endpoint.target_end) << 17;
  benchmark_sink ^= static_cast<u32>(endpoint.score);
}

void consume(const Alignment &alignment, const CigarSequence &cigar) {
  u64 value = alignment.query_begin + 3U * alignment.target_begin;
  for (const CigarOp operation : cigar.ops) {
    value = value * 1315423911U + operation.length * 5U +
            static_cast<u8>(operation.kind);
  }
  benchmark_sink ^= value;
}

template <typename Score>
AlignmentScore score(Sequence query, Sequence target,
                     const ScoreScheme &scoring, AlignmentMode mode,
                     Arena &arena) {
  const std::array<Sequence, 1> targets{target};
  std::array<AlignmentScore, 1> output{};
  antidiagonal<Score>(query, targets, scoring, output, mode, arena);
  return output[0];
}

}

int main(int argc, char **argv) {
  const usize length =
      argc > 1 ? static_cast<usize>(std::strtoull(argv[1], nullptr, 10)) : 4096;
  const double seconds = argc > 2 ? std::atof(argv[2]) : 0.1;
  const std::string_view mode_name = argc > 3 ? argv[3] : "global";
  const AlignmentMode mode =
      mode_name == "local" ? AlignmentMode::Local : AlignmentMode::Global;
  const Data data = make_data(length);
  const ScoreScheme scoring = *ScoreScheme::make(2, -1, -3, -1);
  Arena arena;

  const bool use_i32 = length > 16000;
  AlignmentScore endpoint =
      use_i32 ? score<i32>(data.query, data.target, scoring, mode, arena)
              : score<i16>(data.query, data.target, scoring, mode, arena);
  const double score_seconds = median_time(
      [&] {
        endpoint =
            use_i32 ? score<i32>(data.query, data.target, scoring, mode, arena)
                    : score<i16>(data.query, data.target, scoring, mode, arena);
        consume(endpoint);
      },
      seconds);

  Alignment alignment{};
  CigarSequence cigar;
  const double trace_seconds = median_time(
      [&] {
        if (!traceback(data.query, data.target, endpoint, scoring, mode, arena,
                       alignment, cigar)) {
          std::abort();
        }
        consume(alignment, cigar);
      },
      seconds);

  std::puts("length\tmode\tscore_seconds\ttrace_seconds\toverhead_percent\t"
            "traces_per_second");
  std::printf("%zu\t%.*s\t%.9f\t%.9f\t%.2f\t%.0f\n", length,
              static_cast<int>(mode_name.size()), mode_name.data(),
              score_seconds, trace_seconds,
              100.0 * trace_seconds / score_seconds, 1.0 / trace_seconds);
  return benchmark_sink == 0x123456789abcdef0ULL ? 1 : 0;
}
