#include <benchmark/benchmark.h>
#include <cstdlib>
#include <format>
#include <map>
#include <print>
#include <regex>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "bench.h"

namespace actoralign {

enum class Width : u8 {
  Auto,
  I16,
  I32
};

struct Case {
  std::string name;
  const Dataset *dataset;
  Mode mode;
  Scoring scoring;
  Kernel kernel;
  Width width = Width::Auto;
  usize max_batch = 0;
  bool trace = false;
  const LibKernel *lib = nullptr;
};

struct Prepared {
  Seq query;
  Kernel kernel;
  std::vector<Seq> targets;
  usize first;
  usize query_index;
};

static std::vector<Prepared> prepare(const Case &c) {
  std::vector<Prepared> prepared;
  if (c.lib) {
    const std::vector<Seq> targets = dataset_targets(*c.dataset);
    for (usize index = 0; index < seq_count(c.dataset->queries); ++index)
      prepared.push_back({seq_get(c.dataset->queries, SeqId{static_cast<u32>(index)}),
                          c.kernel,
                          targets,
                          0,
                          index});
    return prepared;
  }
  const BatchPlan plan =
      batch_plan_make(c.dataset->queries,
                      c.dataset->targets,
                      c.scoring,
                      {.mode = c.mode, .kernel = c.kernel, .max_batch = c.max_batch});
  for (const Batch &batch : plan.batches) {
    Prepared &item = prepared.emplace_back(seq_get(c.dataset->queries, batch.query),
                                           batch.kernel,
                                           std::vector<Seq>{},
                                           batch.begin,
                                           batch.query.value);
    for (usize position = batch.begin; position < batch.end; ++position)
      item.targets.push_back(seq_get(c.dataset->targets, plan.order[position]));
  }
  return prepared;
}

static void score_prepared(const Case &c,
                           const Prepared &item,
                           Arena *arena,
                           std::span<AlignScore> scores,
                           std::vector<i32> *lib_scores,
                           ByteHint *hint) {
  if (c.lib) {
    c.lib->score(item.query, item.targets, c.scoring, c.mode, lib_scores);
    return;
  }
  if (c.width == Width::Auto)
    score_batch(item.kernel, item.query, item.targets, c.scoring, c.mode, arena, scores, hint);
  else
    score_batch_as(item.kernel,
                   c.width == Width::I16,
                   item.query,
                   item.targets,
                   c.scoring,
                   c.mode,
                   arena,
                   scores);
}

static void run(benchmark::State &state, const Case *c) {
  const std::vector<Prepared> prepared = prepare(*c);
  usize widest = 0;
  for (const Prepared &item : prepared)
    widest = std::max(widest, item.targets.size());
  std::vector<AlignScore> scores(widest);
  std::vector<i32> lib_scores;
  Cigar cigar;
  Arena arena;
  u64 traced = 0;
  // One byte hint per query, as the runtime keeps it.
  std::vector<ByteHint> hints(seq_count(c->dataset->queries));
  for (auto _ : state) {
    for (const Prepared &item : prepared) {
      score_prepared(*c, item, &arena, scores, &lib_scores, &hints[item.query_index]);
      benchmark::DoNotOptimize(scores.data());
      benchmark::DoNotOptimize(lib_scores.data());
      if (!c->trace)
        continue;
      for (usize index = 0; index < item.targets.size(); ++index) {
        const AlignScore endpoint = scores[index];
        if (endpoint.query_end == 0 || endpoint.target_end == 0)
          continue;
        traceback(item.query, item.targets[index], endpoint, c->scoring, c->mode, &arena, cigar);
        benchmark::DoNotOptimize(cigar.data());
        ++traced;
      }
    }
  }
  state.SetItemsProcessed(static_cast<int64_t>(dataset_cells(*c->dataset) * state.iterations()));
  state.counters["batches"] = static_cast<double>(prepared.size());
  if (c->trace)
    state.counters["traced"] = static_cast<double>(traced) / state.iterations();
}

static std::vector<Case> make_cases(const std::vector<Dataset> &datasets,
                                    const std::vector<LibKernel> &libs,
                                    std::span<const NamedScoring> schemes) {
  std::vector<Case> cases;
  auto add = [&](const Dataset &dataset,
                 const NamedMode &mode,
                 const NamedScoring &gaps,
                 const char *kernel_name,
                 Kernel kernel,
                 const char *width_name,
                 Width width,
                 usize batch,
                 bool trace,
                 const LibKernel *lib) {
    cases.push_back({std::format("{}/{}/{}/{}/{}/batch{}{}",
                                 dataset.name,
                                 mode.name,
                                 gaps.name,
                                 kernel_name,
                                 width_name,
                                 batch,
                                 trace ? "/trace" : ""),
                     &dataset,
                     mode.mode,
                     gaps.scoring,
                     kernel,
                     width,
                     batch,
                     trace,
                     lib});
  };
  for (const Dataset &dataset : datasets)
    for (const NamedScoring &gaps : schemes)
      for (const NamedMode &mode : MODES) {
        const bool widths = dataset.name == "medium_uniform" || dataset.name == "long_uniform";
        const bool trace = dataset.name.starts_with("identity") || dataset.name == "medium_uniform";
        for (const NamedKernel &kernel : KERNELS) {
          add(dataset,
              mode,
              gaps,
              kernel.name,
              kernel.kernel,
              "auto",
              Width::Auto,
              0,
              false,
              nullptr);
          if (widths && kernel.kernel != Kernel::Automatic) {
            add(dataset,
                mode,
                gaps,
                kernel.name,
                kernel.kernel,
                "i16",
                Width::I16,
                0,
                false,
                nullptr);
            add(dataset,
                mode,
                gaps,
                kernel.name,
                kernel.kernel,
                "i32",
                Width::I32,
                0,
                false,
                nullptr);
          }
          if (kernel.kernel != Kernel::Interseq)
            continue;
          add(dataset,
              mode,
              gaps,
              kernel.name,
              kernel.kernel,
              "auto",
              Width::Auto,
              1,
              false,
              nullptr);
          if (dataset.name == "occupancy")
            for (const usize batch : {2, 4, 8, 16})
              add(dataset,
                  mode,
                  gaps,
                  kernel.name,
                  kernel.kernel,
                  "auto",
                  Width::Auto,
                  batch,
                  false,
                  nullptr);
        }
        if (trace && (mode.mode == Mode::Local || mode.mode == Mode::Global))
          add(dataset,
              mode,
              gaps,
              "automatic",
              Kernel::Automatic,
              "auto",
              Width::Auto,
              0,
              true,
              nullptr);
        for (const LibKernel &lib : libs) {
          const bool gap_ok = scoring_linear(gaps.scoring) ? lib.linear : lib.affine;
          if ((lib.modes & mode_bit(mode.mode)) && gap_ok)
            add(dataset,
                mode,
                gaps,
                lib.name,
                Kernel::Automatic,
                "lib",
                Width::Auto,
                0,
                false,
                &lib);
        }
      }
  return cases;
}

// The reference for a case is a kernel of another layout at 32 bits, where nothing saturates:
// interseq checks striped, striped checks everything else and the libraries.
static Kernel reference_kernel(const Case &c) {
  return c.kernel == Kernel::Striped && !c.lib ? Kernel::Interseq : Kernel::Striped;
}

static bool validate(const std::vector<Case> &cases, const std::regex &filter) {
  std::map<std::tuple<const Dataset *, Mode, i8, i8, Kernel>, std::vector<AlignScore>> oracle;
  Arena arena;
  usize failed_cases = 0;
  for (const Case &c : cases) {
    if (!std::regex_search(c.name, filter))
      continue;
    const Kernel reference = reference_kernel(c);
    const auto key =
        std::make_tuple(c.dataset, c.mode, c.scoring.gap_open, c.scoring.gap_extend, reference);
    std::vector<AlignScore> &expected = oracle[key];
    const usize targets = seq_count(c.dataset->targets);
    if (expected.empty()) {
      const std::vector<Seq> all = dataset_targets(*c.dataset);
      expected.resize(seq_count(c.dataset->queries) * targets);
      for (usize query = 0; query < seq_count(c.dataset->queries); ++query)
        score_batch_as(reference,
                       false,
                       seq_get(c.dataset->queries, SeqId{static_cast<u32>(query)}),
                       all,
                       c.scoring,
                       c.mode,
                       &arena,
                       std::span(expected).subspan(query * targets, targets));
    }
    usize mismatches = 0;
    std::vector<AlignScore> scores;
    std::vector<i32> lib_scores;
    std::vector<ByteHint> hints(seq_count(c.dataset->queries));
    for (const Prepared &item : prepare(c)) {
      scores.resize(item.targets.size());
      score_prepared(c, item, &arena, scores, &lib_scores, &hints[item.query_index]);
      const usize query = static_cast<usize>(item.query.data() - c.dataset->queries.bases.data());
      const usize query_index = std::ranges::upper_bound(c.dataset->queries.seq_offsets, query) -
                                c.dataset->queries.seq_offsets.begin() - 1;
      for (usize index = 0; index < item.targets.size(); ++index) {
        const usize target =
            static_cast<usize>(item.targets[index].data() - c.dataset->targets.bases.data());
        const usize target_index =
            std::ranges::upper_bound(c.dataset->targets.seq_offsets, target) -
            c.dataset->targets.seq_offsets.begin() - 1;
        const AlignScore want = expected[query_index * targets + target_index];
        const bool same = c.lib ? lib_scores[index] == want.score
                                : scores[index].score == want.score &&
                                      scores[index].query_end == want.query_end &&
                                      scores[index].target_end == want.target_end;
        if (same)
          continue;
        if (mismatches < 3)
          std::println("  {} query {} target {}: expected {} got {}",
                       c.name,
                       query_index,
                       target_index,
                       want.score,
                       c.lib ? lib_scores[index] : scores[index].score);
        ++mismatches;
      }
    }
    std::println(
        "{:<72} {}", c.name, mismatches ? std::format("FAIL {} mismatches", mismatches) : "ok");
    failed_cases += mismatches != 0;
  }
  std::println("validation: {} failed cases", failed_cases);
  return failed_cases == 0;
}

} // namespace actoralign

int main(int argc, char **argv) {
  using namespace actoralign;
  const std::string directory = option_take(&argc, argv, "--dataset", "dataset/kernels");
  const std::string validate_filter = option_take(&argc, argv, "--validate", "");
  const bool list_cases = option_take(&argc, argv, "--list", "") == "1";
  const bool low = option_take(&argc, argv, "--scoring", "default") == "low";
  const std::vector<Dataset> datasets = dataset_discover(directory);
  const std::vector<LibKernel> libs = lib_kernels();
  const std::vector<Case> cases = make_cases(datasets, libs, low ? GAPS_LOW : GAPS);
  if (list_cases) {
    for (const Case &c : cases)
      std::println("{}", c.name);
    return 0;
  }
  if (!validate_filter.empty())
    return validate(cases, std::regex(validate_filter == "all" ? "." : validate_filter)) ? 0 : 1;
  for (const Case &c : cases)
    benchmark::RegisterBenchmark(c.name, run, &c)->Unit(benchmark::kMillisecond)->UseRealTime();
  benchmark::Initialize(&argc, argv);
  benchmark::RunSpecifiedBenchmarks();
  benchmark::Shutdown();
}
