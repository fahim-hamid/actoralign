#include <benchmark/benchmark.h>
#include <cstdlib>
#include <format>
#include <map>
#include <print>
#include <span>
#include <string>
#include <tuple>
#include <vector>

#include "bench.h"

namespace actoralign {

// `Bytes` is the local byte pass alone: targets that pass a byte are counted, not redone.
enum class Width : u8 {
  Auto,
  Bytes,
  I16,
  I32
};

struct NamedWidth {
  const char *name;
  Width width;
};

static const NamedWidth WIDTHS[] = {
    {"auto", Width::Auto}, {"i8", Width::Bytes}, {"i16", Width::I16}, {"i32", Width::I32}};

// `dataset/mode/gaps/kernel/width/batchN[/trace]`. A library case has width `lib`.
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
  if (c.lib)
    return c.lib->score(item.query, item.targets, c.scoring, c.mode, lib_scores);
  if (c.width == Width::Auto)
    return score_batch(
        item.kernel, item.query, item.targets, c.scoring, c.mode, arena, scores, hint);
  if (c.width == Width::Bytes)
    return score_batch_bytes(item.kernel, item.query, item.targets, c.scoring, arena, scores);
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
  u64 saturated = 0;
  // One byte hint per query, as the runtime keeps it.
  std::vector<ByteHint> hints(seq_count(c->dataset->queries));
  for (auto _ : state) {
    for (const Prepared &item : prepared) {
      score_prepared(*c, item, &arena, scores, &lib_scores, &hints[item.query_index]);
      benchmark::DoNotOptimize(scores.data());
      benchmark::DoNotOptimize(lib_scores.data());
      if (c->width == Width::Bytes)
        for (usize index = 0; index < item.targets.size(); ++index)
          saturated += scores[index].score == SCORE_SATURATED;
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
  const double pairs = static_cast<double>(seq_count(c->dataset->queries)) *
                       static_cast<double>(seq_count(c->dataset->targets)) *
                       static_cast<double>(state.iterations());
  state.SetItemsProcessed(static_cast<int64_t>(dataset_cells(*c->dataset) * state.iterations()));
  state.counters["batches"] = static_cast<double>(prepared.size());
  if (c->trace)
    state.counters["traced"] = static_cast<double>(traced) / pairs;
  if (c->width == Width::Bytes)
    state.counters["saturated"] = static_cast<double>(saturated) / pairs;
}

static usize longest(const SeqStore &store) {
  usize extent = 0;
  for (usize index = 0; index < seq_count(store); ++index)
    extent = std::max<usize>(extent, store.seq_offsets[index + 1] - store.seq_offsets[index]);
  return extent;
}

static Case case_parse(const std::string &name,
                       std::map<std::string, Dataset> *datasets,
                       const std::string &directory,
                       const std::vector<LibKernel> &libs,
                       std::span<const NamedScoring, 2> schemes) {
  const std::vector<std::string> fields = case_fields(name, 6, 7);
  if (fields.size() == 7 && fields[6] != "trace")
    fatal("case {}: the seventh field can only be trace", name);
  const NamedScoring &gaps = fields[2] == schemes[0].name ? schemes[0] : schemes[1];
  if (fields[2] != gaps.name)
    fatal("unknown gap model {}; one of {} {}", fields[2], schemes[0].name, schemes[1].name);
  Case c{.name = name,
         .dataset = &dataset_get(datasets, directory, fields[0]),
         .mode = case_named(MODES, "mode", fields[1]).mode,
         .scoring = gaps.scoring,
         .kernel = Kernel::Automatic,
         .max_batch = case_number(fields[5], "batch"),
         .trace = fields.size() == 7};
  for (const LibKernel &lib : libs)
    if (fields[3] == lib.name)
      c.lib = &lib;
  if (c.lib) {
    const bool gap_ok = scoring_linear(c.scoring) ? c.lib->linear : c.lib->affine;
    if (fields[4] != "lib" || c.max_batch != 0 || c.trace)
      fatal("case {}: a library case is {}/lib/batch0", name, c.lib->name);
    if (!(c.lib->modes & mode_bit(c.mode)) || !gap_ok)
      fatal("case {}: {} does not support this mode and gap model", name, c.lib->name);
    return c;
  }
  c.kernel = case_named(KERNELS, "kernel or library", fields[3]).kernel;
  c.width = case_named(WIDTHS, "width", fields[4]).width;
  if (c.width != Width::Bytes)
    return c;
  const bool has_bytes =
      c.kernel == Kernel::Automatic || c.kernel == Kernel::Striped || c.kernel == Kernel::Interseq;
  if (c.mode != Mode::Local || !has_bytes || c.trace)
    fatal("case {}: the byte pass is local, striped or interseq, without traceback", name);
  if (!score_fits_i16(longest(c.dataset->queries), longest(c.dataset->targets), c.scoring, c.mode))
    fatal("case {}: the byte pass needs sequences whose scores fit 16 bits", name);
  return c;
}

static void list_fields(const std::vector<LibKernel> &libs) {
  for (const NamedMode &mode : MODES)
    std::println("mode {}", mode.name);
  for (const NamedScoring &gaps : GAPS)
    std::println("gaps {}", gaps.name);
  for (const NamedKernel &kernel : KERNELS)
    std::println("kernel {}", kernel.name);
  for (const NamedWidth &width : WIDTHS)
    std::println("width {}", width.name);
  for (const LibKernel &lib : libs) {
    std::string modes;
    for (const NamedMode &mode : MODES)
      if (lib.modes & mode_bit(mode.mode))
        modes += std::format("{}{}", modes.empty() ? "" : ",", mode.name);
    std::println("lib {} {} {}{}{}",
                 lib.name,
                 modes,
                 lib.linear ? "linear" : "",
                 lib.linear && lib.affine ? "," : "",
                 lib.affine ? "affine" : "");
  }
}

// The reference for a case is a kernel of another layout at 32 bits, where nothing saturates:
// interseq checks striped, striped checks everything else and the libraries.
static Kernel reference_kernel(const Case &c) {
  return c.kernel == Kernel::Striped && !c.lib ? Kernel::Interseq : Kernel::Striped;
}

static bool validate(const std::vector<Case> &cases) {
  std::map<std::tuple<const Dataset *, Mode, i8, i8, Kernel>, std::vector<AlignScore>> oracle;
  Arena arena;
  usize failed_cases = 0;
  for (const Case &c : cases) {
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
        // A byte case leaves saturated targets unscored; the others must be exact.
        if (c.width == Width::Bytes && scores[index].score == SCORE_SATURATED)
          continue;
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
  const bool validating = option_take(&argc, argv, "--validate", "") == "1";
  const bool listing = option_take(&argc, argv, "--list", "") == "1";
  const bool low = option_take(&argc, argv, "--scoring", "default") == "low";
  const std::vector<std::string> names = option_take_all(&argc, argv, "--case");
  const std::vector<LibKernel> libs = lib_kernels();
  if (listing) {
    list_fields(libs);
    return 0;
  }
  if (names.empty())
    fatal("no cases; pass --case=dataset/mode/gaps/kernel/width/batchN[/trace] once per case, "
          "--list=1 prints the field values");
  std::map<std::string, Dataset> datasets;
  std::vector<Case> cases;
  for (const std::string &name : names)
    cases.push_back(case_parse(name, &datasets, directory, libs, low ? GAPS_LOW : GAPS));
  if (validating)
    return validate(cases) ? 0 : 1;
  for (const Case &c : cases)
    benchmark::RegisterBenchmark(c.name, run, &c)->Unit(benchmark::kMillisecond)->UseRealTime();
  benchmark::Initialize(&argc, argv);
  benchmark::RunSpecifiedBenchmarks();
  benchmark::Shutdown();
}
