#include "runtime/runtime.h"

#include <algorithm>
#include <atomic>
#include <caf/all.hpp>
#include <caf/log/level.hpp>
#include <caf/logger.hpp>
#include <deque>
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
constexpr double i16_linear_interseq_min_occupancy = 0.5859375;
constexpr double i16_affine_interseq_min_occupancy = 0.4296875;
constexpr double i32_linear_interseq_min_occupancy = 0.725;
constexpr double i32_affine_interseq_min_occupancy = 0.5;
std::atomic_flag affinity_warning = ATOMIC_FLAG_INIT;

void initialize_caf() {
  static std::once_flag once;
  std::call_once(once, caf::core::init_global_meta_objects);
}

struct Batch {
  SequenceId query;
  AlignmentKernel kernel;
  usize target_begin;
  usize target_end;
};

struct BatchPlan {
  std::vector<SequenceId> target_order;
  std::vector<Batch> batches;
};

struct BatchResult {
  std::vector<output::TargetAlignment> alignments;
  std::vector<CigarOp> cigar_ops;
};

AlignmentKernel automatic_kernel(usize query_length,
                                 std::span<const SequenceId> target_ids,
                                 const SequenceStore &targets,
                                 const ScoreScheme &scoring,
                                 AlignmentMode mode) {
  usize target_extent = 0;
  double target_bases = 0;
  bool use_i16 = true;
  for (const SequenceId target : target_ids) {
    const usize target_length = targets.sequence(target).size();
    target_extent = std::max(target_extent, target_length);
    target_bases += static_cast<double>(target_length);
    use_i16 &= score_fits_i16(query_length, target_length, scoring, mode);
  }

  const bool linear = scoring.gap_open == scoring.gap_extend;
  const usize physical_count = align_up(target_ids.size(), interseq_batch_size(use_i16));
  const double occupancy = target_extent == 0
                               ? 1.0
                               : target_bases / (static_cast<double>(physical_count) *
                                                 static_cast<double>(target_extent));
  const double threshold =
      use_i16 ? (linear ? i16_linear_interseq_min_occupancy : i16_affine_interseq_min_occupancy)
              : (linear ? i32_linear_interseq_min_occupancy : i32_affine_interseq_min_occupancy);
  return occupancy >= threshold ? AlignmentKernel::Interseq : AlignmentKernel::Antidiagonal;
}

BatchPlan make_batches(const SequenceStore &queries,
                       const SequenceStore &targets,
                       const ScoreScheme &scoring,
                       AlignConfig align_config,
                       usize max_batch_size) {
  AA_TIME(BatchBuild);

  BatchPlan result;
  result.target_order.resize(targets.size());
  for (usize target = 0; target < targets.size(); ++target) {
    result.target_order[target] = SequenceId{static_cast<u32>(target)};
  }
  std::sort(
      result.target_order.begin(), result.target_order.end(), [&](SequenceId lhs, SequenceId rhs) {
        const usize lhs_length = targets.sequence(lhs).size();
        const usize rhs_length = targets.sequence(rhs).size();
        return lhs_length != rhs_length ? lhs_length > rhs_length : lhs.value < rhs.value;
      });

  for (usize query_index = 0; query_index < queries.size(); ++query_index) {
    const SequenceId query{static_cast<u32>(query_index)};
    const usize query_length = queries.sequence(query).size();
    usize target_begin = 0;
    while (target_begin < result.target_order.size()) {
      const usize first_target_length = targets.sequence(result.target_order[target_begin]).size();
      const bool use_i16 =
          score_fits_i16(query_length, first_target_length, scoring, align_config.mode);
      usize width = align_config.kernel == AlignmentKernel::Automatic ||
                            align_config.kernel == AlignmentKernel::Interseq
                        ? interseq_batch_size(use_i16)
                        : usize{1};
      if (max_batch_size != 0) {
        width = std::min(width, max_batch_size);
      }
      usize target_end =
          std::min(result.target_order.size(), target_begin + std::max<usize>(1, width));
      while (target_end > target_begin + 1) {
        const usize last_target_length =
            targets.sequence(result.target_order[target_end - 1]).size();
        if (score_fits_i16(query_length, last_target_length, scoring, align_config.mode) ==
            use_i16) {
          break;
        }
        --target_end;
      }

      AlignmentKernel kernel = align_config.kernel;
      if (kernel == AlignmentKernel::Automatic) {
        kernel = automatic_kernel(query_length,
                                  std::span<const SequenceId>(result.target_order)
                                      .subspan(target_begin, target_end - target_begin),
                                  targets,
                                  scoring,
                                  align_config.mode);
      }
      if (kernel == AlignmentKernel::Antidiagonal &&
          align_config.kernel == AlignmentKernel::Automatic) {
        while (target_begin < target_end) {
          result.batches.push_back({query, kernel, target_begin, target_begin + 1});
          ++target_begin;
        }
      } else {
        result.batches.push_back({query, kernel, target_begin, target_end});
        target_begin = target_end;
      }
    }
  }

  return result;
}

struct QueryWork {
  output::QueryResult result;
  std::string encoded;
  usize batch_begin = 0;
  usize batch_end = 0;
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
  std::vector<BatchResult> batch_results;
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

void initialize_affinity(Worker &worker) {
  if (worker.cpu == any_cpu) {
    return;
  }
  const u32 cpu = std::exchange(worker.cpu, any_cpu);
  if (!os::bind_current_thread(cpu) && !affinity_warning.test_and_set(std::memory_order_relaxed)) {
    caf::logger::log(caf::log::level::warning,
                     "actoralign",
                     "failed to bind compute workers to CPUs; continuing without affinity");
  }
}

void compute_batch(caf::stateful_actor<Worker> *self, usize batch_index) {
  AA_TIME(Batch);
  auto &state = self->state();
  const Batch batch = state.run->plan.batches[batch_index];
  AA_ASSERT(batch.target_begin < batch.target_end &&
                batch.target_end <= state.run->plan.target_order.size(),
            "alignment batch is out of bounds");

  const SequenceView query = state.run->queries.sequence(batch.query);
  const usize batch_size = batch.target_end - batch.target_begin;

  state.targets.clear();
  state.targets.reserve(batch_size);
  u64 batch_cells = 0;
  for (usize target_index = batch.target_begin; target_index < batch.target_end; ++target_index) {
    const SequenceView target =
        state.run->targets.sequence(state.run->plan.target_order[target_index]);
    state.targets.push_back(target);
    batch_cells += static_cast<u64>(query.size()) * static_cast<u64>(target.size());
  }
  state.scores.resize(batch_size);
  {
    AA_TIME_WORK(Kernel, batch_cells);
    score_batch(batch.kernel,
                query,
                state.targets,
                state.run->scoring,
                state.run->config.mode,
                state.arena,
                state.scores);
  }

  BatchResult &result = state.run->batch_results[batch_index];
  usize alignment_count = 0;
  usize traceback_failures = 0;
  for (usize index = 0; index < batch_size; ++index) {
    const AlignmentScore endpoint = state.scores[index];
    if (endpoint.score < state.run->config.score_threshold ||
        (state.run->config.mode == AlignmentMode::Local && endpoint.score == 0)) {
      continue;
    }

    const SequenceId target = state.run->plan.target_order[batch.target_begin + index];
    Alignment alignment;
    const TracebackStatus status = traceback(query,
                                             state.targets[index],
                                             endpoint,
                                             state.run->scoring,
                                             state.run->config.mode,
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
    result.cigar_ops.insert(result.cigar_ops.end(), state.cigar.ops.begin(), state.cigar.ops.end());
    result.alignments.push_back({target, alignment});
    ++alignment_count;
  }
  AA_COUNT(Alignments, alignment_count);
  AA_COUNT(CigarOps, result.cigar_ops.size());
  AA_COUNT(TracebackFailures, traceback_failures);
}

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
        initialize_affinity(state);
        compute_batch(self, batch_index);
        self->mail(caf::actor_cast<caf::actor>(self), batch_index).send(state.coordinator);
      },
      [self](i64 query) {
        AA_TIME(ActorCompute);
        auto &state = self->state();
        QueryWork &work = state.run->query_work[static_cast<usize>(query)];
        work.encoded = output::encode(state.run->writer, work.result);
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
        auto written = run->encode_in_workers
                           ? output::write(run->writer, work.result.query, work.encoded)
                           : output::write(run->writer, work.result);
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
  std::deque<usize> pending_batches;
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

void admit_queries(Coordinator &state) {
  while (state.admitted_queries < state.query_window &&
         state.next_query_to_admit < state.run->query_work.size()) {
    const usize query = state.next_query_to_admit++;
    ++state.admitted_queries;
    const QueryWork &work = state.run->query_work[query];
    for (usize batch_index = work.batch_begin; batch_index < work.batch_end; ++batch_index) {
      state.pending_batches.push_back(batch_index);
    }
  }
}

void dispatch_batches(caf::event_based_actor *self, Coordinator &state) {
  while (!state.failed && !state.pending_batches.empty() && !state.idle_workers.empty()) {
    const caf::actor compute = std::move(state.idle_workers.back());
    state.idle_workers.pop_back();
    const usize batch_index = state.pending_batches.front();
    state.pending_batches.pop_front();
    self->mail(static_cast<u64>(batch_index)).send(compute);
  }
}

void write_ready(caf::event_based_actor *self, Coordinator &state) {
  if (!state.failed && !state.output_busy &&
      state.next_query_to_write < state.next_query_to_admit &&
      state.run->query_work[state.next_query_to_write].remaining_batches == 0 &&
      (!state.run->encode_in_workers ||
       state.run->query_work[state.next_query_to_write].encoded_ready)) {
    state.output_busy = true;
    self->mail(static_cast<u64>(state.next_query_to_write)).send(state.writer);
  }
}

void schedule(caf::event_based_actor *self, Coordinator &state) {
  dispatch_batches(self, state);
  write_ready(self, state);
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

void assemble_query(Run &run, usize query) {
  QueryWork &work = run.query_work[query];
  output::QueryResult &result = work.result;
  usize alignment_count = 0;
  usize cigar_count = 0;
  for (usize batch_index = work.batch_begin; batch_index < work.batch_end; ++batch_index) {
    alignment_count += run.batch_results[batch_index].alignments.size();
    cigar_count += run.batch_results[batch_index].cigar_ops.size();
  }
  result.alignments.reserve(alignment_count);
  result.cigar_ops.reserve(cigar_count);
  for (usize batch_index = work.batch_begin; batch_index < work.batch_end; ++batch_index) {
    BatchResult &batch = run.batch_results[batch_index];
    const usize offset = result.cigar_ops.size();
    for (output::TargetAlignment &alignment : batch.alignments) {
      alignment.alignment.cigar_offset += offset;
      result.alignments.push_back(alignment);
    }
    result.cigar_ops.insert(result.cigar_ops.end(), batch.cigar_ops.begin(), batch.cigar_ops.end());
    batch = {};
  }
  std::stable_sort(
      result.alignments.begin(), result.alignments.end(), [](const auto &lhs, const auto &rhs) {
        if (lhs.alignment.score != rhs.alignment.score) {
          return lhs.alignment.score > rhs.alignment.score;
        }
        if (lhs.target.value != rhs.target.value) {
          return lhs.target.value < rhs.target.value;
        }
        if (lhs.alignment.target_begin != rhs.alignment.target_begin) {
          return lhs.alignment.target_begin < rhs.alignment.target_begin;
        }
        if (lhs.alignment.target_end != rhs.alignment.target_end) {
          return lhs.alignment.target_end < rhs.alignment.target_end;
        }
        if (lhs.alignment.query_begin != rhs.alignment.query_begin) {
          return lhs.alignment.query_begin < rhs.alignment.query_begin;
        }
        return lhs.alignment.query_end < rhs.alignment.query_end;
      });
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
  admit_queries(state);
  schedule(self, state);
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
          assemble_query(*state.run, query);
          if (state.run->encode_in_workers) {
            self->mail(static_cast<i64>(query)).send(compute);
            schedule(self, state);
            return;
          }
        }
        state.idle_workers.push_back(compute);
        schedule(self, state);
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
        schedule(self, state);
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
        work.result = {.query = SequenceId{static_cast<u32>(query)}};
        work.encoded = {};
        ++state.next_query_to_write;
        --state.admitted_queries;
        state.output_busy = false;
        admit_queries(state);
        schedule(self, state);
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
      .batch_results = std::vector<BatchResult>(batch_count),
      .query_work = std::vector<QueryWork>(queries.size()),
  });
  for (usize query = 0; query < queries.size(); ++query) {
    run->query_work[query].result.query = SequenceId{static_cast<u32>(query)};
    if (batch_count == 0 && encode_in_workers) {
      run->query_work[query].encoded_ready = true;
    }
  }
  for (usize batch_index = 0; batch_index < run->plan.batches.size(); ++batch_index) {
    const Batch batch = run->plan.batches[batch_index];
    const usize query = batch.query.value;
    AA_ASSERT(query < queries.size(), "query id is out of bounds");
    QueryWork &work = run->query_work[query];
    if (work.remaining_batches == 0) {
      work.batch_begin = batch_index;
    } else {
      AA_ASSERT(work.batch_end == batch_index, "query batches are not contiguous");
    }
    work.batch_end = batch_index + 1;
    ++work.remaining_batches;
  }

  initialize_caf();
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
