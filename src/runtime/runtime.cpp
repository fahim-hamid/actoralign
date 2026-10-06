#include "runtime/runtime.h"

#include <algorithm>
#include <atomic>
#include <caf/all.hpp>
#include <caf/log/level.hpp>
#include <caf/logger.hpp>
#include <limits>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

#include "align/traceback/traceback.h"
#include "instrument.h"
#include "os/os.h"

namespace actoralign::runtime {
namespace {

constexpr u32 any_cpu = std::numeric_limits<u32>::max();
std::atomic_flag affinity_warning = ATOMIC_FLAG_INIT;

struct QueryWork {
  AlignmentResult result;
  std::string encoded;
  usize remaining_batches = 0;
  bool encoded_ready = false;
};

struct Run {
  const SequenceStore &queries;
  const SequenceStore &targets;
  BatchPlan plan;
  ScoreScheme scoring;
  AlignConfig config;
  bool encode_in_workers;
  output::Writer writer;
  std::vector<AlignmentResult> batch_results;
  std::vector<QueryWork> query_work;
};

struct Worker {
  std::shared_ptr<Run> run;
  caf::actor coordinator;
  Arena arena;
  std::vector<SequenceView> targets;
  std::vector<AlignmentScore> scores;
  CigarSequence cigar;
  u32 cpu = any_cpu;
};

caf::behavior compute_worker(caf::stateful_actor<Worker> *self,
                             std::shared_ptr<Run> run,
                             caf::actor coordinator,
                             u32 cpu) {
  self->state().run = std::move(run);
  self->state().coordinator = std::move(coordinator);
  self->state().cpu = cpu;
  return {
      [self](u64 batch_index) {
        AA_TIME(ActorCompute);
        auto &state = self->state();
        if (state.cpu != any_cpu) {
          const u32 cpu = std::exchange(state.cpu, any_cpu);
          if (!os::bind_current_thread(cpu) &&
              !affinity_warning.test_and_set(std::memory_order_relaxed)) {
            caf::logger::log(caf::log::level::warning,
                             "actoralign",
                             "failed to bind compute workers to CPUs; continuing without affinity");
          }
        }
        {
          AA_TIME(Batch);
          Run &run = *state.run;
          const Batch batch = run.plan.batches[batch_index];
          AA_ASSERT(batch.target_begin < batch.target_end &&
                        batch.target_end <= run.plan.target_order.size(),
                    "alignment batch is out of bounds");

          const SequenceView query = run.queries.sequence(batch.query);
          const usize batch_size = batch.target_end - batch.target_begin;

          state.targets.clear();
          state.targets.reserve(batch_size);
          u64 batch_cells = 0;
          for (usize target_index = batch.target_begin; target_index < batch.target_end;
               ++target_index) {
            const SequenceView target = run.targets.sequence(run.plan.target_order[target_index]);
            state.targets.push_back(target);
            batch_cells += static_cast<u64>(query.size()) * static_cast<u64>(target.size());
          }
          state.scores.resize(batch_size);
          {
            AA_TIME_WORK(Kernel, batch_cells);
            score_batch(batch.kernel,
                        query,
                        state.targets,
                        run.scoring,
                        run.config.mode,
                        state.arena,
                        state.scores);
          }

          AlignmentResult &result = run.batch_results[batch_index];
          usize alignment_count = 0;
          usize traceback_failures = 0;
          for (usize index = 0; index < batch_size; ++index) {
            const AlignmentScore endpoint = state.scores[index];
            if ((endpoint.query_end == 0 && endpoint.target_end == 0) ||
                endpoint.score < run.config.score_threshold ||
                (run.config.mode == AlignmentMode::Local && endpoint.score == 0)) {
              continue;
            }

            const SequenceId target = run.plan.target_order[batch.target_begin + index];
            Alignment alignment;
            const TracebackStatus status = traceback(query,
                                                     state.targets[index],
                                                     endpoint,
                                                     run.scoring,
                                                     run.config.mode,
                                                     state.arena,
                                                     alignment,
                                                     state.cigar);
            if (status != TracebackStatus::Ok) {
              ++traceback_failures;
              self->mail(static_cast<u64>(batch.query.value),
                         static_cast<u64>(target.value),
                         endpoint.score,
                         endpoint.query_end,
                         endpoint.target_end,
                         static_cast<u8>(status))
                  .send(state.coordinator);
              continue;
            }

            alignment.cigar_offset = result.cigar_ops.size();
            result.cigar_ops.insert(
                result.cigar_ops.end(), state.cigar.ops.begin(), state.cigar.ops.end());
            result.alignments.push_back({target, alignment});
            ++alignment_count;
          }
          AA_COUNT(Alignments, alignment_count);
          AA_COUNT(CigarOps, result.cigar_ops.size());
          AA_COUNT(TracebackFailures, traceback_failures);
        }
        self->mail(caf::actor_cast<caf::actor>(self), batch_index).send(state.coordinator);
      },
      [self](i64 query) {
        AA_TIME(ActorCompute);
        auto &state = self->state();
        QueryWork &work = state.run->query_work[static_cast<usize>(query)];
        work.encoded =
            output::encode(state.run->writer, SequenceId{static_cast<u32>(query)}, work.result);
        self->mail(caf::actor_cast<caf::actor>(self), query).send(state.coordinator);
      },
      [self](caf::close_atom) {
        self->quit();
      },
  };
}

caf::behavior output_worker(caf::event_based_actor *self,
                            const std::shared_ptr<Run> &run,
                            const caf::actor &coordinator) {
  return {
      [self, run, coordinator](u64 query) {
        AA_TIME(ActorOutput);
        QueryWork &work = run->query_work[query];
        auto written =
            run->encode_in_workers
                ? output::write(run->writer, SequenceId{static_cast<u32>(query)}, work.encoded)
                : output::write(run->writer, SequenceId{static_cast<u32>(query)}, work.result);
        std::string error;
        if (!written) {
          error = std::move(written.error());
        }
        self->mail(query, std::move(error)).send(coordinator);
        if (!written) {
          self->quit();
        }
      },
      [self, run, coordinator](caf::close_atom) {
        AA_TIME(ActorOutput);
        auto finished = output::finish(run->writer);
        std::string error;
        if (!finished) {
          error = std::move(finished.error());
        }
        self->mail(caf::ok_atom_v, std::move(error)).send(coordinator);
        self->quit();
      },
  };
}

struct Coordinator {
  std::shared_ptr<Run> run;
  caf::actor client;
  caf::actor writer;
  usize next_batch = 0;
  usize admitted_batch_end = 0;
  std::vector<caf::actor> idle_workers;
  usize workers_alive = 0;
  usize next_query_to_admit = 0;
  usize next_query_to_write = 0;
  usize admitted_queries = 0;
  usize query_window = 1;
  bool output_busy = false;
  bool failed = false;
  usize traceback_failures = 0;
  usize logged_traceback_failures = 0;
  std::string error;
};

constexpr usize traceback_log_limit = 16;

std::string_view traceback_status_name(u8 status) {
  switch (static_cast<TracebackStatus>(status)) {
  case TracebackStatus::Ok:
    return "ok";
  case TracebackStatus::EndpointNotFound:
    return "endpoint not found";
  case TracebackStatus::InvalidPath:
    return "invalid path";
  }
  return "unknown";
}

void schedule(caf::stateful_actor<Coordinator> *self) {
  auto &state = self->state();
  if (state.failed) {
    return;
  }
  while (state.admitted_queries < state.query_window &&
         state.next_query_to_admit < state.run->query_work.size()) {
    const usize query = state.next_query_to_admit++;
    ++state.admitted_queries;
    state.admitted_batch_end = state.run->plan.query_offsets[query + 1];
  }
  while (state.next_batch < state.admitted_batch_end && !state.idle_workers.empty()) {
    const caf::actor compute = std::move(state.idle_workers.back());
    state.idle_workers.pop_back();
    const usize batch = state.next_batch++;
    self->mail(static_cast<u64>(batch)).send(compute);
  }
  if (!state.output_busy && state.next_query_to_write < state.next_query_to_admit) {
    const QueryWork &work = state.run->query_work[state.next_query_to_write];
    if (work.remaining_batches == 0 && (!state.run->encode_in_workers || work.encoded_ready)) {
      state.output_busy = true;
      self->mail(static_cast<u64>(state.next_query_to_write)).send(state.writer);
    }
  }
}

void close_worker(caf::event_based_actor *self, Coordinator &state, const caf::actor &compute) {
  self->mail(caf::close_atom_v).send(compute);
  AA_ASSERT(state.workers_alive != 0, "invalid streaming worker count");
  --state.workers_alive;
}

void close_idle_workers(caf::event_based_actor *self, Coordinator &state) {
  for (const caf::actor &compute : state.idle_workers) {
    close_worker(self, state, compute);
  }
  state.idle_workers.clear();
}

void complete(caf::stateful_actor<Coordinator> *self) {
  auto &state = self->state();
  if (state.workers_alive != 0) {
    return;
  }
  if (state.traceback_failures != 0) {
    caf::logger::log(caf::log::level::error,
                     "actoralign",
                     "skipped {} alignment(s) after traceback failure; {} detail message(s) "
                     "suppressed",
                     state.traceback_failures,
                     state.traceback_failures - state.logged_traceback_failures);
  }
  self->mail(std::move(state.error)).send(state.client);
  self->quit();
}

caf::behavior coordinator(caf::stateful_actor<Coordinator> *self,
                          std::shared_ptr<Run> run,
                          caf::actor client,
                          std::vector<u32> worker_cpus) {
  AA_TIME(ActorCoordinator);
  auto &state = self->state();
  const usize worker_count = worker_cpus.size();
  state.run = std::move(run);
  state.client = std::move(client);
  state.workers_alive = worker_count;
  const usize query_count = state.run->query_work.size();
  const usize average_batches =
      query_count == 0 ? 1
                       : std::max<usize>(1, ceil_div(state.run->plan.batches.size(), query_count));
  state.query_window =
      std::min(query_count, std::max<usize>(1, ceil_div(worker_count * 2, average_batches) + 1));

  const caf::actor coordinator_handle = caf::actor_cast<caf::actor>(self);
  state.writer = self->spawn<caf::detached>(output_worker, state.run, coordinator_handle);
  for (const u32 cpu : worker_cpus) {
    state.idle_workers.push_back(
        self->spawn<caf::detached>(compute_worker, state.run, coordinator_handle, cpu));
  }
  schedule(self);
  if (state.run->query_work.empty()) {
    self->mail(caf::close_atom_v).send(state.writer);
  }

  return {
      [self](u64 query, u64 target, i32 score, u32 query_end, u32 target_end, u8 status) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        ++state.traceback_failures;
        if (state.logged_traceback_failures < traceback_log_limit) {
          ++state.logged_traceback_failures;
          caf::logger::log(caf::log::level::error,
                           "actoralign",
                           "traceback failed ({}) for query {} target {} at score {} endpoint "
                           "({}, {}); skipping alignment",
                           traceback_status_name(status),
                           query,
                           target,
                           score,
                           query_end,
                           target_end);
        }
      },
      [self](const caf::actor &compute, u64 batch_index) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        AA_ASSERT(batch_index < state.run->batch_results.size(), "invalid completed batch index");
        if (state.failed) {
          close_worker(self, state, compute);
          complete(self);
          return;
        }

        const usize query = state.run->plan.batches[batch_index].query.value;
        QueryWork &work = state.run->query_work[query];
        AA_ASSERT(work.remaining_batches != 0, "invalid remaining batch count");
        --work.remaining_batches;
        if (work.remaining_batches == 0) {
          const auto &offsets = state.run->plan.query_offsets;
          work.result =
              merge_batches(std::span(state.run->batch_results)
                                .subspan(offsets[query], offsets[query + 1] - offsets[query]));
          if (state.run->encode_in_workers) {
            self->mail(static_cast<i64>(query)).send(compute);
            schedule(self);
            return;
          }
        }
        state.idle_workers.push_back(compute);
        schedule(self);
      },
      [self](const caf::actor &compute, i64 query_value) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (state.failed) {
          close_worker(self, state, compute);
          complete(self);
          return;
        }
        const usize query = static_cast<usize>(query_value);
        state.run->query_work[query].encoded_ready = true;
        state.idle_workers.push_back(compute);
        schedule(self);
      },
      [self](caf::ok_atom, std::string error) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (!error.empty()) {
          state.error = std::move(error);
        }
        close_idle_workers(self, state);
        complete(self);
      },
      [self](u64 query, std::string error) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (!error.empty()) {
          state.failed = true;
          state.error = std::move(error);
          close_idle_workers(self, state);
          complete(self);
          return;
        }

        AA_ASSERT(query == state.next_query_to_write, "writer acknowledged the wrong query");
        QueryWork &work = state.run->query_work[query];
        work.result = {};
        work.encoded = {};
        ++state.next_query_to_write;
        --state.admitted_queries;
        state.output_busy = false;
        schedule(self);
        if (state.next_query_to_write == state.run->query_work.size()) {
          self->mail(caf::close_atom_v).send(state.writer);
        }
      },
  };
}

} // namespace

std::expected<void, std::string> align_to(const SequenceStore &queries,
                                          const SequenceStore &targets,
                                          const ScoreScheme &scoring,
                                          AlignConfig align_config,
                                          Config runtime_config,
                                          output::Writer writer) {
  AA_ASSERT(runtime_config.threads != 0, "runtime thread count must be greater than zero");
  BatchPlan plan =
      make_batches(queries, targets, scoring, align_config, runtime_config.max_batch_size);
  const usize batch_count = plan.batches.size();
  usize worker_count = std::min(runtime_config.threads, batch_count);
  const std::span<const u32> available_cpus = os::worker_cpus();
  if (!available_cpus.empty()) {
    worker_count = std::min(worker_count, available_cpus.size());
  }
  std::vector<u32> worker_cpus(worker_count, any_cpu);
  if (!available_cpus.empty()) {
    std::ranges::copy(available_cpus.first(worker_count), worker_cpus.begin());
  }
  AA_COUNT(Queries, queries.size());
  AA_COUNT(Targets, targets.size());
  AA_COUNT(Pairs, checked_mul(queries.size(), targets.size()));
  AA_COUNT(Batches, batch_count);
  AA_COUNT(Workers, worker_count);

  const bool encode_in_workers = output::can_encode(writer);
  auto run = std::make_shared<Run>(Run{
      .queries = queries,
      .targets = targets,
      .plan = std::move(plan),
      .scoring = scoring,
      .config = align_config,
      .encode_in_workers = encode_in_workers,
      .writer = std::move(writer),
      .batch_results = std::vector<AlignmentResult>(batch_count),
      .query_work = std::vector<QueryWork>(queries.size()),
  });
  for (usize query = 0; query < queries.size(); ++query) {
    QueryWork &work = run->query_work[query];
    work.remaining_batches = run->plan.query_offsets[query + 1] - run->plan.query_offsets[query];
    work.encoded_ready = work.remaining_batches == 0 && encode_in_workers;
  }

  static std::once_flag caf_initialized;
  std::call_once(caf_initialized, caf::core::init_global_meta_objects);
  caf::actor_system_config caf_config;
  caf_config.set("caf.scheduler.max-threads", 1u);
  caf_config.set("caf.logger.console.verbosity", "error");
  caf::actor_system system{caf_config};
  std::string error;
  {
    caf::scoped_actor client{system};
    const caf::actor client_handle = caf::actor_cast<caf::actor>(client);
    system.spawn(coordinator, run, client_handle, std::move(worker_cpus));
    client->receive([&](std::string result) {
      error = std::move(result);
    });
  }
  system.await_all_actors_done();
  if (!error.empty()) {
    return std::unexpected(std::move(error));
  }
  return {};
}

} // namespace actoralign::runtime
