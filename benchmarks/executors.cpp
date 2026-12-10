#include <atomic>
#include <benchmark/benchmark.h>
#include <format>
#include <string>
#include <thread>
#include <vector>

#include "bench.h"

namespace actoralign {

struct Work {
  Seq query;
  Kernel kernel;
  std::vector<Seq> targets;
};

// `dataset/mode/gaps/executor/tN/batchN`: `direct` scores in the calling thread, `pool` in N
// threads bound in the runtime's worker order.
struct ExecutorCase {
  std::string name;
  const Dataset *dataset;
  Mode mode;
  Scoring scoring;
  usize threads;
  usize max_batch;
  bool pool;
};

static std::vector<Work> plan_work(const ExecutorCase &c) {
  const BatchPlan plan = batch_plan_make(c.dataset->queries,
                                         c.dataset->targets,
                                         c.scoring,
                                         {.mode = c.mode, .max_batch = c.max_batch});
  std::vector<Work> work;
  for (const Batch &batch : plan.batches) {
    Work &item = work.emplace_back(seq_get(c.dataset->queries, batch.query), batch.kernel);
    for (usize position = batch.begin; position < batch.end; ++position)
      item.targets.push_back(seq_get(c.dataset->targets, plan.order[position]));
  }
  return work;
}

static void score_all(const ExecutorCase &c,
                      std::span<const Work> work,
                      std::atomic<usize> *next,
                      Arena *arena,
                      std::vector<AlignScore> *scores) {
  for (usize index = next->fetch_add(1); index < work.size(); index = next->fetch_add(1)) {
    const Work &item = work[index];
    scores->resize(item.targets.size());
    score_batch(item.kernel, item.query, item.targets, c.scoring, c.mode, arena, *scores);
    benchmark::DoNotOptimize(scores->data());
  }
}

static void run(benchmark::State &state, const ExecutorCase *c) {
  const std::vector<Work> work = plan_work(*c);
  const std::span<const u32> cpus = os_worker_cpus();
  std::vector<Arena> arenas(c->threads);
  std::vector<std::vector<AlignScore>> scores(c->threads);
  for (auto _ : state) {
    std::atomic<usize> next = 0;
    if (!c->pool) {
      score_all(*c, work, &next, &arenas[0], &scores[0]);
      continue;
    }
    std::vector<std::jthread> pool;
    for (usize thread = 0; thread < c->threads; ++thread)
      pool.emplace_back([&, thread] {
        if (thread < cpus.size())
          os_bind_thread(cpus[thread]);
        score_all(*c, work, &next, &arenas[thread], &scores[thread]);
      });
  }
  state.SetItemsProcessed(static_cast<int64_t>(dataset_cells(*c->dataset) * state.iterations()));
  state.counters["batches"] = static_cast<double>(work.size());
}

static ExecutorCase case_parse(const std::string &name,
                               std::map<std::string, Dataset> *datasets,
                               const std::string &directory) {
  const std::vector<std::string> fields = case_fields(name, 6, 6);
  if (fields[3] != "direct" && fields[3] != "pool")
    fatal("unknown executor {}; one of direct pool", fields[3]);
  const usize threads = case_number(fields[4], "t");
  const usize available =
      os_worker_cpus().empty() ? std::thread::hardware_concurrency() : os_worker_cpus().size();
  if (threads == 0 || threads > available)
    fatal("case {} wants {} threads, {} are available", name, threads, available);
  if (fields[3] == "direct" && threads != 1)
    fatal("case {}: the direct executor has one thread", name);
  return {name,
          &dataset_get(datasets, directory, fields[0]),
          case_named(MODES, "mode", fields[1]).mode,
          case_named(GAPS, "gap model", fields[2]).scoring,
          threads,
          case_number(fields[5], "batch"),
          fields[3] == "pool"};
}

} // namespace actoralign

int main(int argc, char **argv) {
  using namespace actoralign;
  const std::string directory = option_take(&argc, argv, "--dataset", "dataset/kernels");
  const std::vector<std::string> names = option_take_all(&argc, argv, "--case");
  if (names.empty())
    fatal("no cases; pass --case=dataset/mode/gaps/direct|pool/tN/batchN, once per case");
  std::map<std::string, Dataset> datasets;
  std::vector<ExecutorCase> cases;
  for (const std::string &name : names)
    cases.push_back(case_parse(name, &datasets, directory));
  for (const ExecutorCase &c : cases)
    benchmark::RegisterBenchmark(c.name, run, &c)->Unit(benchmark::kMillisecond)->UseRealTime();
  benchmark::Initialize(&argc, argv);
  benchmark::RunSpecifiedBenchmarks();
  benchmark::Shutdown();
}
