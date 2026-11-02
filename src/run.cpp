#include "run.h"

#include <algorithm>
#include <atomic>
#include <caf/all.hpp>
#include <limits>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

namespace actoralign {

constexpr u32 ANY_CPU = std::numeric_limits<u32>::max();

struct QueryWork {
  std::atomic<usize> remaining = 0;
  std::atomic<bool> ready = false;
  std::string encoded;
};

struct Run {
  const SeqStore &queries;
  const SeqStore &targets;
  Scoring scoring;
  AlignConfig config;
  Format format;
  const OutContext &context;
  Out *out;
  BatchPlan plan;
  std::vector<AlignResult> results;
  std::vector<QueryWork> work;
  std::vector<ByteHint> hints;
};

struct Worker {
  std::shared_ptr<Run> run;
  caf::actor coordinator;
  Arena arena;
  std::vector<Seq> targets;
  std::vector<AlignScore> scores;
  Cigar cigar;
  u32 cpu = ANY_CPU;
};

static void worker_bind(Worker &worker) {
  if (worker.cpu == ANY_CPU)
    return;
  static std::atomic_flag warned;
  if (!os_bind_thread(std::exchange(worker.cpu, ANY_CPU)) && !warned.test_and_set())
    std::println(stderr, "warning: failed to bind compute workers to CPUs");
}

static void worker_score(Run &run, Worker &worker, usize batch_index) {
  const Batch batch = run.plan.batches[batch_index];
  const Seq query = seq_get(run.queries, batch.query);
  worker.targets.clear();
  for (usize position = batch.begin; position < batch.end; ++position)
    worker.targets.push_back(seq_get(run.targets, run.plan.order[position]));
  worker.scores.resize(worker.targets.size());
  score_batch(batch.kernel,
              query,
              worker.targets,
              run.scoring,
              run.config.mode,
              &worker.arena,
              worker.scores,
              &run.hints[batch.query.value]);

  AlignResult &result = run.results[batch_index];
  for (usize index = 0; index < worker.targets.size(); ++index) {
    const AlignScore endpoint = worker.scores[index];
    if (endpoint.query_end == 0 || endpoint.target_end == 0 ||
        endpoint.score < run.config.score_threshold)
      continue;
    Alignment alignment = traceback(query,
                                    worker.targets[index],
                                    endpoint,
                                    run.scoring,
                                    run.config.mode,
                                    &worker.arena,
                                    worker.cigar);
    alignment.cigar_offset = result.cigar.size();
    result.cigar.insert(result.cigar.end(), worker.cigar.begin(), worker.cigar.end());
    result.hits.push_back({run.plan.order[batch.begin + index], alignment});
  }
}

static void worker_encode_if_last(Run &run, usize query) {
  QueryWork &work = run.work[query];
  if (work.remaining.fetch_sub(1, std::memory_order_acq_rel) != 1)
    return;
  const auto &offsets = run.plan.query_offsets;
  const AlignResult merged = batch_merge(
      std::span(run.results).subspan(offsets[query], offsets[query + 1] - offsets[query]));
  work.encoded = out_encode(run.format, run.context, SeqId{static_cast<u32>(query)}, merged);
  work.ready.store(true, std::memory_order_release);
}

static caf::behavior compute_actor(caf::stateful_actor<Worker> *self,
                                   std::shared_ptr<Run> run,
                                   caf::actor coordinator,
                                   u32 cpu) {
  self->state().run = std::move(run);
  self->state().coordinator = std::move(coordinator);
  self->state().cpu = cpu;
  return {
      [self](u64 batch_index) {
        Worker &worker = self->state();
        worker_bind(worker);
        worker_score(*worker.run, worker, batch_index);
        worker_encode_if_last(*worker.run, worker.run->plan.batches[batch_index].query.value);
        self->mail(caf::actor_cast<caf::actor>(self), batch_index).send(worker.coordinator);
      },
      [self](caf::close_atom) {
        self->quit();
      },
  };
}

static caf::behavior output_actor(caf::event_based_actor *self,
                                  const std::shared_ptr<Run> &run,
                                  const caf::actor &coordinator) {
  return {
      [self, run, coordinator](u64 query) {
        QueryWork &work = run->work[query];
        out_write(run->out, work.encoded);
        work.encoded = {};
        self->mail(query).send(coordinator);
      },
      [self](caf::close_atom) {
        self->quit();
      },
  };
}

struct Coordinator {
  std::shared_ptr<Run> run;
  caf::actor client;
  caf::actor writer;
  std::vector<caf::actor> idle;
  usize alive = 0;
  usize next_batch = 0;
  usize admitted_end = 0;
  usize next_admit = 0;
  usize next_write = 0;
  usize admitted = 0;
  usize window = 1;
  bool writing = false;
  bool closing = false;
};

static void schedule(caf::stateful_actor<Coordinator> *self) {
  Coordinator &st = self->state();
  Run &run = *st.run;
  while (st.admitted < st.window && st.next_admit < run.work.size()) {
    st.admitted_end = run.plan.query_offsets[++st.next_admit];
    ++st.admitted;
  }
  while (st.next_batch < st.admitted_end && !st.idle.empty()) {
    const caf::actor worker = std::move(st.idle.back());
    st.idle.pop_back();
    self->mail(static_cast<u64>(st.next_batch++)).send(worker);
  }
  const bool writable = st.next_write < st.next_admit &&
                        run.work[st.next_write].ready.load(std::memory_order_acquire);
  if (writable && !st.writing) {
    st.writing = true;
    self->mail(static_cast<u64>(st.next_write)).send(st.writer);
  }
}

static void release_idle(caf::stateful_actor<Coordinator> *self) {
  Coordinator &st = self->state();
  for (const caf::actor &worker : st.idle)
    self->mail(caf::close_atom_v).send(worker);
  st.alive -= st.idle.size();
  st.idle.clear();
  if (st.alive == 0) {
    self->mail(caf::ok_atom_v).send(st.client);
    self->quit();
  }
}

static caf::behavior coordinator_actor(caf::stateful_actor<Coordinator> *self,
                                       std::shared_ptr<Run> run,
                                       caf::actor client,
                                       std::vector<u32> cpus) {
  Coordinator &st = self->state();
  const usize queries = run->work.size();
  const usize per_query = std::max<usize>(1, ceil_div(run->plan.batches.size(), queries));
  st.run = std::move(run);
  st.client = std::move(client);
  st.alive = cpus.size();
  st.window = std::min(queries, std::max<usize>(1, ceil_div(cpus.size() * 2, per_query) + 1));
  const caf::actor self_handle = caf::actor_cast<caf::actor>(self);
  st.writer = self->spawn<caf::detached>(output_actor, st.run, self_handle);
  for (const u32 cpu : cpus)
    st.idle.push_back(self->spawn<caf::detached>(compute_actor, st.run, self_handle, cpu));
  schedule(self);

  return {
      [self](const caf::actor &worker, u64) {
        Coordinator &st = self->state();
        if (st.closing) {
          self->mail(caf::close_atom_v).send(worker);
          --st.alive;
          if (st.alive == 0) {
            self->mail(caf::ok_atom_v).send(st.client);
            self->quit();
          }
          return;
        }
        st.idle.push_back(worker);
        schedule(self);
      },
      [self](u64) {
        Coordinator &st = self->state();
        ++st.next_write;
        --st.admitted;
        st.writing = false;
        if (st.next_write < st.run->work.size()) {
          schedule(self);
          return;
        }
        st.closing = true;
        self->mail(caf::close_atom_v).send(st.writer);
        release_idle(self);
      },
  };
}

void run_align(const SeqStore &queries,
               const SeqStore &targets,
               Scoring scoring,
               AlignConfig config,
               usize threads,
               Format format,
               const OutContext &context,
               Out *out) {
  BatchPlan plan = batch_plan_make(queries, targets, scoring, config);
  const usize batch_count = plan.batches.size();
  const std::span<const u32> available = os_worker_cpus();
  usize count = std::min(threads, batch_count);
  if (!available.empty())
    count = std::min(count, available.size());
  std::vector<u32> cpus(count, ANY_CPU);
  if (!available.empty())
    std::ranges::copy(available.first(count), cpus.begin());

  auto run = std::make_shared<Run>(Run{
      .queries = queries,
      .targets = targets,
      .scoring = scoring,
      .config = config,
      .format = format,
      .context = context,
      .out = out,
      .plan = std::move(plan),
      .results = std::vector<AlignResult>(batch_count),
      .work = std::vector<QueryWork>(seq_count(queries)),
      .hints = std::vector<ByteHint>(seq_count(queries)),
  });
  for (usize query = 0; query < seq_count(queries); ++query)
    run->work[query].remaining =
        run->plan.query_offsets[query + 1] - run->plan.query_offsets[query];

  static std::once_flag initialized;
  std::call_once(initialized, caf::core::init_global_meta_objects);
  caf::actor_system_config caf_config;
  caf_config.set("caf.scheduler.max-threads", 1u);
  caf_config.set("caf.logger.console.verbosity", "error");
  caf::actor_system system{caf_config};
  {
    caf::scoped_actor client{system};
    system.spawn(coordinator_actor, run, caf::actor_cast<caf::actor>(client), std::move(cpus));
    client->receive([](caf::ok_atom) {});
  }
  system.await_all_actors_done();
}

} // namespace actoralign
