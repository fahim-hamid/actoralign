#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string_view>
#include <vector>

#include "kernels.h"

namespace {

using namespace actoralign;
using Clock = std::chrono::steady_clock;

volatile u64 benchmark_sink = 0;
std::string_view kernel_filter;

struct Data {
  std::vector<Base> query;
  std::vector<std::vector<Base>> target_storage;
  std::vector<SequenceView> targets;
};

Data make_data(usize query_length,
               usize target_length,
               usize target_count,
               bool bitset_encoding,
               bool ambiguous) {
  Data data;
  u64 random = 0x9e3779b97f4a7c15ULL;
  const auto next = [&] {
    random ^= random >> 12;
    random ^= random << 25;
    random ^= random >> 27;
    const u8 symbol = static_cast<u8>((random * 0x2545f4914f6cdd1dULL) >> 62);
    if (!bitset_encoding) {
      return Base{symbol};
    }
    u8 value = static_cast<u8>(u8{1} << symbol);
    if (ambiguous && (random & 15U) == 0) {
      const u8 second = static_cast<u8>(u8{1} << ((symbol + 1 + (random >> 8) % 3) & 3U));
      value |= second;
    }
    if (ambiguous && (random & 127U) == 0) {
      value = 0;
    }
    return Base{value};
  };

  data.query.resize(query_length);
  std::generate(data.query.begin(), data.query.end(), next);
  data.target_storage.resize(target_count);
  data.targets.reserve(target_count);
  for (auto &target : data.target_storage) {
    target.resize(target_length);
    std::generate(target.begin(), target.end(), next);
    data.targets.emplace_back(target);
  }
  return data;
}

template <typename Function>
double median_time(Function &&function, double minimum_seconds) {
  std::vector<double> samples;
  samples.reserve(7);
  for (usize sample = 0; sample < 7; ++sample) {
    function();
    usize iterations = 1;
    double elapsed = 0;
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
    samples.push_back(elapsed / static_cast<double>(iterations));
  }
  std::sort(samples.begin(), samples.end());
  return samples[samples.size() / 2];
}

void consume(std::span<const AlignmentScore> output) {
  u64 value = 0;
  for (const AlignmentScore result : output) {
    value = value * 1315423911U + result.query_end * 3U + result.target_end * 5U +
            static_cast<u32>(result.score);
  }
  benchmark_sink ^= value;
}

template <typename Score, typename Function>
void report(std::string_view kernel,
            std::string_view alphabet,
            std::string_view mode,
            usize query_length,
            usize target_length,
            usize target_count,
            double minimum_seconds,
            Function &&function) {
  if (!kernel_filter.empty() && kernel_filter != kernel) {
    return;
  }
  const double seconds = median_time(function, minimum_seconds);
  const double cells =
      static_cast<double>(query_length) * static_cast<double>(target_length) * target_count;
  std::printf("%.*s\t%s\t%.*s\t%.*s\t%zu\t%zu\t%zu\t%.9f\t%.6f\n",
              static_cast<int>(kernel.size()),
              kernel.data(),
              sizeof(Score) == 2 ? "i16" : "i32",
              static_cast<int>(alphabet.size()),
              alphabet.data(),
              static_cast<int>(mode.size()),
              mode.data(),
              query_length,
              target_length,
              target_count,
              seconds,
              cells / seconds / 1e9);
}

template <typename Score>
void run_case(usize query_length,
              usize target_length,
              usize target_count,
              AlignmentMode mode,
              double minimum_seconds,
              bool bitset_encoding,
              bool ambiguous) {
  auto data = make_data(query_length, target_length, target_count, bitset_encoding, ambiguous);
  const ScoreScheme scoring = *ScoreScheme::make(2, -1, -3, -1);
  std::vector<AlignmentScore> output(target_count);
  Arena arena;
  const std::string_view mode_name = mode == AlignmentMode::Local ? "local" : "global";
  const std::string_view alphabet = ambiguous ? "iupac" : "canonical";

  report<Score>("scalar",
                alphabet,
                mode_name,
                query_length,
                target_length,
                target_count,
                minimum_seconds,
                [&] {
                  scalar(data.query, data.targets, scoring, mode, arena, output);
                  consume(output);
                });
  report<Score>("striped",
                alphabet,
                mode_name,
                query_length,
                target_length,
                target_count,
                minimum_seconds,
                [&] {
                  striped<Score>(data.query, data.targets, scoring, mode, arena, output);
                  consume(output);
                });
  report<Score>(
      "scan", alphabet, mode_name, query_length, target_length, target_count, minimum_seconds, [&] {
        scan<Score>(data.query, data.targets, scoring, mode, arena, output);
        consume(output);
      });
  report<Score>("antidiagonal",
                alphabet,
                mode_name,
                query_length,
                target_length,
                target_count,
                minimum_seconds,
                [&] {
                  antidiagonal<Score>(data.query, data.targets, scoring, mode, arena, output);
                  consume(output);
                });
  report<Score>("interseq",
                alphabet,
                mode_name,
                query_length,
                target_length,
                target_count,
                minimum_seconds,
                [&] {
                  interseq<Score>(data.query, data.targets, scoring, mode, arena, output);
                  consume(output);
                });
}

} // namespace

int main(int argc, char **argv) {
  const double minimum_seconds = argc > 1 ? std::atof(argv[1]) : 0.1;
  kernel_filter = argc > 2 ? argv[2] : "";
  const bool bitset_encoding = argc <= 3 || std::string_view(argv[3]) != "legacy";
  const bool custom_shape = argc > 6;
  const usize query_length = custom_shape ? std::strtoull(argv[4], nullptr, 10) : 0;
  const usize target_length = custom_shape ? std::strtoull(argv[5], nullptr, 10) : 0;
  const usize target_count = custom_shape ? std::strtoull(argv[6], nullptr, 10) : 0;
  const bool include_ambiguous = argc <= 7 || std::string_view(argv[7]) != "canonical";

  std::puts("kernel\twidth\talphabet\tmode\tquery\ttarget\tcount\tseconds\tgcups");
  for (const AlignmentMode mode : {AlignmentMode::Local, AlignmentMode::Global}) {
    if (custom_shape) {
      run_case<i16>(
          query_length, target_length, target_count, mode, minimum_seconds, bitset_encoding, false);
      run_case<i32>(
          query_length, target_length, target_count, mode, minimum_seconds, bitset_encoding, false);
      if (bitset_encoding && include_ambiguous) {
        run_case<i16>(query_length, target_length, target_count, mode, minimum_seconds, true, true);
        run_case<i32>(query_length, target_length, target_count, mode, minimum_seconds, true, true);
      }
      continue;
    }
    run_case<i16>(256, 256, 64, mode, minimum_seconds, bitset_encoding, false);
    run_case<i32>(256, 256, 64, mode, minimum_seconds, bitset_encoding, false);
    run_case<i16>(1024, 256, 64, mode, minimum_seconds, bitset_encoding, false);
    run_case<i32>(1024, 256, 64, mode, minimum_seconds, bitset_encoding, false);
    if (bitset_encoding) {
      run_case<i16>(256, 256, 64, mode, minimum_seconds, true, true);
      run_case<i32>(256, 256, 64, mode, minimum_seconds, true, true);
    }
  }
  return benchmark_sink == 0x123456789abcdef0ULL ? 1 : 0;
}
