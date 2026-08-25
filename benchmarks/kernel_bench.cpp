#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <span>
#include <string_view>
#include <vector>

#ifdef ACTORALIGN_OLD_API
#include "kernels/antidiagonal.h"
#include "kernels/interseq.h"
#include "kernels/scalar.h"
#include "kernels/scan.h"
#include "kernels/striped.h"
#else
#include "kernels.h"
#endif

namespace {
using namespace actoralign;
using Clock = std::chrono::steady_clock;

volatile std::uint64_t benchmark_sink;
std::string_view benchmark_filter;

struct Data {
  std::vector<Base> query_storage;
  std::vector<std::vector<Base>> target_storage;
  std::vector<Sequence> targets;
};

Data make_data(usize query_length, usize target_length, usize target_count) {
  Data data;
  std::uint64_t state = 0x9e3779b97f4a7c15ULL;
  const auto next_base = [&]() mutable {
    state ^= state >> 12;
    state ^= state << 25;
    state ^= state >> 27;
    return Base{static_cast<u8>((state * 0x2545f4914f6cdd1dULL) >> 62)};
  };
  data.query_storage.resize(query_length);
  std::generate(data.query_storage.begin(), data.query_storage.end(), next_base);
  data.target_storage.resize(target_count);
  data.targets.reserve(target_count);
  for (auto &target : data.target_storage) {
    target.resize(target_length);
    std::generate(target.begin(), target.end(), next_base);
    data.targets.emplace_back(target);
  }
  return data;
}

template <class Function>
double time_call(Function &&function, double minimum_seconds) {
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
      iterations *= std::min<usize>(
          16, std::max<usize>(2, static_cast<usize>(minimum_seconds / std::max(elapsed, 1e-9))));
    }
  } while (elapsed < minimum_seconds);
  return elapsed / static_cast<double>(iterations);
}

void consume(std::span<const AlignmentScore> output) {
  std::uint64_t value = 0;
  for (const auto &result : output) {
    value = value * 1315423911U + result.query_end * 3U +
            result.target_end * 5U + static_cast<u32>(result.score);
  }
  benchmark_sink = benchmark_sink ^ value;
}

#ifdef ACTORALIGN_OLD_API
ScoreScheme make_scoring() { return ScoreScheme{2, -1, -3, -1}; }
AlignFlags mode_flag(bool local) {
  return local ? AlignFlags::Local : AlignFlags::Global;
}
#else
ScoreScheme make_scoring() { return *ScoreScheme::make(2, -1, -3, -1); }
AlignmentMode mode_flag(bool local) {
  return local ? AlignmentMode::Local : AlignmentMode::Global;
}
#endif

template <typename Score, class Function>
void report(std::string_view version, std::string_view kernel,
            std::string_view mode, usize query_length, usize target_length,
            usize target_count, double minimum_seconds, Function &&function) {
  if (!benchmark_filter.empty() && benchmark_filter != kernel) {
    return;
  }
  std::vector<double> samples;
  samples.reserve(5);
  for (int sample = 0; sample < 5; ++sample) {
    samples.push_back(time_call(function, minimum_seconds));
  }
  std::sort(samples.begin(), samples.end());
  const double seconds = samples[samples.size() / 2];
  const double cells = static_cast<double>(query_length) * target_length * target_count;
  std::printf("%.*s\t%.*s\t%s\t%.*s\t%zu\t%zu\t%zu\t%.9f\t%.6f\n",
              static_cast<int>(version.size()), version.data(),
              static_cast<int>(kernel.size()), kernel.data(),
              sizeof(Score) == 2 ? "i16" : "i32",
              static_cast<int>(mode.size()), mode.data(), query_length,
              target_length, target_count, seconds, cells / seconds / 1e9);
}

template <typename Score>
void run_case(std::string_view version, usize query_length, usize target_length,
              usize target_count, bool local, double minimum_seconds) {
  auto data = make_data(query_length, target_length, target_count);
  const Sequence query = data.query_storage;
  const auto targets = std::span<const Sequence>(data.targets);
  const ScoreScheme scoring = make_scoring();
  std::vector<AlignmentScore> output(target_count);
  const auto mode = mode_flag(local);
  const std::string_view mode_name = local ? "local" : "global";

#ifdef ACTORALIGN_OLD_API
  std::vector<Score> scalar_workspace(scalar_size<Score>(targets.front()));
  report<Score>(version, "scalar", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    for (usize i = 0; i < targets.size(); ++i) {
      output[i] = scalar<Score>(query, targets[i], scoring, scalar_workspace, mode);
    }
    consume(output);
  });

  std::vector<Score> striped_workspace(striped_size<Score>(query, scoring));
  report<Score>(version, "striped", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    striped<Score>(query, targets, scoring, striped_workspace, output, mode);
    consume(output);
  });

  std::vector<Score> scan_workspace(scan_size<Score>(query, targets, scoring));
  report<Score>(version, "scan", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    scan<Score>(query, targets, scoring, scan_workspace, output, mode);
    consume(output);
  });

  std::vector<Score> anti_workspace(antidiagonal_size<Score>(query, targets));
  report<Score>(version, "antidiagonal", mode_name, query_length,
                target_length, target_count, minimum_seconds, [&] {
    antidiagonal<Score>(query, targets, scoring, anti_workspace, output, mode);
    consume(output);
  });

  std::vector<Base> packed(target_length * target_count);
  std::vector<u32> lengths(target_count, static_cast<u32>(target_length));
  for (usize position = 0; position < target_length; ++position) {
    for (usize lane = 0; lane < target_count; ++lane) {
      packed[position * target_count + lane] = targets[lane][position];
    }
  }
  std::vector<Score> interseq_workspace(interseq_size<Score>(packed, lengths));
  report<Score>(version, "interseq", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    interseq<Score>(query, packed, lengths, scoring, interseq_workspace, output,
                    mode);
    consume(output);
  });
#else
  Arena arena;
  report<Score>(version, "scalar", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    scalar(query, targets, scoring, output, mode, arena);
    consume(output);
  });
  report<Score>(version, "striped", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    striped<Score>(query, targets, scoring, output, mode, arena);
    consume(output);
  });
  report<Score>(version, "scan", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    scan<Score>(query, targets, scoring, output, mode, arena);
    consume(output);
  });
  report<Score>(version, "antidiagonal", mode_name, query_length,
                target_length, target_count, minimum_seconds, [&] {
    antidiagonal<Score>(query, targets, scoring, output, mode, arena);
    consume(output);
  });
  report<Score>(version, "interseq", mode_name, query_length, target_length,
                target_count, minimum_seconds, [&] {
    interseq<Score>(query, targets, scoring, output, mode, arena);
    consume(output);
  });
#endif
}

} // namespace

int main(int argc, char **argv) {
  const double minimum_seconds = argc > 1 ? std::atof(argv[1]) : 0.15;
  benchmark_filter = argc > 2 ? argv[2] : "";
#ifdef ACTORALIGN_OLD_API
  constexpr std::string_view version = "old";
#else
  constexpr std::string_view version = "new";
#endif
  std::puts("version\tkernel\twidth\tmode\tquery\ttarget\tcount\tseconds\tgcups");
  for (const bool local : {true, false}) {
    run_case<i16>(version, 256, 256, 64, local, minimum_seconds);
    run_case<i32>(version, 256, 256, 64, local, minimum_seconds);
    run_case<i16>(version, 1024, 256, 64, local, minimum_seconds);
    run_case<i32>(version, 1024, 256, 64, local, minimum_seconds);
  }
}
