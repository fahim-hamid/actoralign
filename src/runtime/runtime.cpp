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
std::atomic_flag affinity_warning = ATOMIC_FLAG_INIT;

void initialize_caf() {
  static std::once_flag once;
  std::call_once(once, caf::core::init_global_meta_objects);
}

struct SequencePairId {
  SequenceId query;
  SequenceId target;
};

struct BatchInfo {
  usize pair_begin;
  usize pair_end;
  AlignmentKernel kernel;
};

struct Batches {
  std::vector<SequencePairId> pairs;
  std::vector<BatchInfo> batches;
};

struct AlignedPair {
  SequencePairId pair;
  Alignment alignment;
};

struct BatchResult {
  std::vector<AlignedPair> pairs;
  std::vector<CigarOp> cigar_ops;
};

struct WorkerScratch {
  std::vector<SequenceView> targets;
  std::vector<AlignmentScore> scores;
  CigarSequence cigar;
};

AlignmentKernel automatic_kernel(usize query_length,
                                 std::span<const SequencePairId> pairs,
                                 const SequenceStore &targets,
                                 const ScoreScheme &scoring,
                                 AlignmentMode mode) {
  usize useful_target_bases = 0;
  usize target_extent = 0;
  bool use_i16 = true;
  for (const SequencePairId pair : pairs) {
    const usize target_length = targets.sequence(pair.target).size();
    useful_target_bases += target_length;
    target_extent = std::max(target_extent, target_length);
    use_i16 &= score_fits_i16(query_length, target_length, scoring, mode);
  }

  const usize width = interseq_batch_size(use_i16);
  const usize physical_count = align_up(pairs.size(), width);
  const double efficiency = target_extent == 0
                                ? 1.0
                                : static_cast<double>(useful_target_bases) /
                                      static_cast<double>(physical_count * target_extent);
  const double minimum_efficiency = use_i16 ? 0.66 : 0.82;
  const usize score_bytes = use_i16 ? sizeof(i16) : sizeof(i32);
  const usize state_rows = scoring.gap_open == scoring.gap_extend ? 1 : 2;
  const usize state_bytes =
      physical_count * (target_extent + 1) * (sizeof(u8) + score_bytes * state_rows);
  constexpr usize maximum_interseq_state = 2 * 1024 * 1024;
  return efficiency >= minimum_efficiency && state_bytes <= maximum_interseq_state
             ? AlignmentKernel::Interseq
             : AlignmentKernel::Antidiagonal;
}

Batches make_batches(const SequenceStore &queries,
                     const SequenceStore &targets,
                     const ScoreScheme &scoring,
                     AlignConfig align_config,
                     Config runtime_config) {
  AA_TIME(BatchBuild);

  Batches result;
  const usize pair_count = checked_mul(queries.size(), targets.size());
  result.pairs.reserve(pair_count);
  std::vector<SequenceId> target_order(targets.size());
  for (usize target = 0; target < targets.size(); ++target) {
    target_order[target] = SequenceId{static_cast<u32>(target)};
  }
  std::sort(target_order.begin(), target_order.end(), [&](SequenceId lhs, SequenceId rhs) {
    const usize lhs_length = targets.sequence(lhs).size();
    const usize rhs_length = targets.sequence(rhs).size();
    return lhs_length != rhs_length ? lhs_length > rhs_length : lhs.value < rhs.value;
  });

  for (usize query_index = 0; query_index < queries.size(); ++query_index) {
    const SequenceId query{static_cast<u32>(query_index)};
    const usize query_length = queries.sequence(query).size();
    const usize query_begin = result.pairs.size();
    for (const SequenceId target : target_order) {
      result.pairs.push_back({query, target});
    }

    usize first_pair = query_begin;
    const usize query_end = result.pairs.size();
    while (first_pair < query_end) {
      const usize first_target_length = targets.sequence(result.pairs[first_pair].target).size();
      const bool use_i16 =
          score_fits_i16(query_length, first_target_length, scoring, align_config.mode);
      usize width = align_config.kernel == AlignmentKernel::Automatic ||
                            align_config.kernel == AlignmentKernel::Interseq
                        ? interseq_batch_size(use_i16)
                        : usize{1};
      if (runtime_config.max_batch_size != 0) {
        width = std::min(width, runtime_config.max_batch_size);
      }
      usize end = std::min(query_end, first_pair + std::max<usize>(1, width));
      while (end > first_pair + 1) {
        const usize last_target_length = targets.sequence(result.pairs[end - 1].target).size();
        if (score_fits_i16(query_length, last_target_length, scoring, align_config.mode) ==
            use_i16) {
          break;
        }
        --end;
      }

      AlignmentKernel kernel = align_config.kernel;
      if (kernel == AlignmentKernel::Automatic) {
        kernel = automatic_kernel(
            query_length,
            std::span<const SequencePairId>(result.pairs).subspan(first_pair, end - first_pair),
            targets,
            scoring,
            align_config.mode);
      }
      if (kernel == AlignmentKernel::Antidiagonal &&
          align_config.kernel == AlignmentKernel::Automatic) {
        while (first_pair < end) {
          result.batches.push_back({first_pair, first_pair + 1, kernel});
          ++first_pair;
        }
      } else {
        result.batches.push_back({first_pair, end, kernel});
        first_pair = end;
      }
    }
  }

  const usize available_workers =
      std::min(runtime_config.threads,
               os::worker_cpus().empty() ? runtime_config.threads : os::worker_cpus().size());
  if (align_config.kernel == AlignmentKernel::Automatic &&
      result.batches.size() * 3 < available_workers * 2) {
    std::vector<BatchInfo> parallel_batches;
    parallel_batches.reserve(pair_count);
    for (const BatchInfo batch : result.batches) {
      if (batch.kernel == AlignmentKernel::Interseq) {
        for (usize pair = batch.pair_begin; pair < batch.pair_end; ++pair) {
          parallel_batches.push_back({pair, pair + 1, AlignmentKernel::Antidiagonal});
        }
      } else {
        parallel_batches.push_back(batch);
      }
    }
    result.batches = std::move(parallel_batches);
  }

  return result;
}

struct BatchRange {
  usize begin = 0;
  usize end = 0;
};

struct Run {
  const SequenceStore &queries;
  const SequenceStore &targets;
  Batches batches;
  ScoreScheme scoring;
  AlignConfig config;
  output::Writer writer;
  std::vector<BatchResult> batch_results;
  std::vector<output::QueryResult> query_results;
  std::vector<std::string> encoded_results;
  std::vector<u8> encoded_ready;
  std::vector<BatchRange> query_batches;
  std::vector<usize> remaining_batches;
};

struct Worker {
  std::shared_ptr<Run> run;
  caf::actor coordinator;
  Arena arena;
  WorkerScratch scratch;
  u32 cpu = any_cpu;
  bool affinity_initialized = false;
};

void compute_batch(caf::stateful_actor<Worker> *self, usize batch_index) {
  AA_TIME(Batch);
  auto &state = self->state();
  const BatchInfo batch = state.run->batches.batches[batch_index];
  AA_ASSERT(batch.pair_begin < batch.pair_end && batch.pair_end <= state.run->batches.pairs.size(),
            "alignment batch is out of bounds");

  const SequencePairId first_pair = state.run->batches.pairs[batch.pair_begin];
  const SequenceView query = state.run->queries.sequence(first_pair.query);
  const usize batch_size = batch.pair_end - batch.pair_begin;

  state.scratch.targets.clear();
  state.scratch.targets.reserve(batch_size);
  u64 batch_cells = 0;
  for (usize pair_index = batch.pair_begin; pair_index < batch.pair_end; ++pair_index) {
    const SequencePairId pair = state.run->batches.pairs[pair_index];
    AA_ASSERT(pair.query.value == first_pair.query.value,
              "all alignments in a batch must share one query");
    const SequenceView target = state.run->targets.sequence(pair.target);
    state.scratch.targets.push_back(target);
    batch_cells += static_cast<u64>(query.size()) * static_cast<u64>(target.size());
  }
  state.scratch.scores.resize(batch_size);
  {
    AA_TIME_WORK(Kernel, batch_cells);
    score_batch(batch.kernel,
                query,
                state.scratch.targets,
                state.run->scoring,
                state.run->config.mode,
                state.arena,
                state.scratch.scores);
  }

  BatchResult &result = state.run->batch_results[batch_index];
  usize alignment_count = 0;
  usize traceback_failures = 0;
  for (usize index = 0; index < batch_size; ++index) {
    const AlignmentScore endpoint = state.scratch.scores[index];
    if (endpoint.score < state.run->config.score_threshold ||
        (state.run->config.mode == AlignmentMode::Local && endpoint.score == 0)) {
      continue;
    }

    const SequencePairId pair = state.run->batches.pairs[batch.pair_begin + index];
    Alignment alignment;
    const TracebackStatus status = traceback(query,
                                             state.scratch.targets[index],
                                             endpoint,
                                             state.run->scoring,
                                             state.run->config.mode,
                                             state.arena,
                                             alignment,
                                             state.scratch.cigar);
    if (status != TracebackStatus::Ok) {
      ++traceback_failures;
      self->mail(static_cast<u64>(pair.query.value),
                 static_cast<u64>(pair.target.value),
                 endpoint.score,
                 endpoint.query_end,
                 endpoint.target_end,
                 static_cast<u8>(status))
          .send(state.coordinator);
      continue;
    }

    alignment.cigar_offset = result.cigar_ops.size();
    result.cigar_ops.insert(
        result.cigar_ops.end(), state.scratch.cigar.ops.begin(), state.scratch.cigar.ops.end());
    result.pairs.push_back({pair, alignment});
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
        if (!state.affinity_initialized) {
          state.affinity_initialized = true;
          if (state.cpu != any_cpu && !os::bind_current_thread(state.cpu) &&
              !affinity_warning.test_and_set(std::memory_order_relaxed)) {
            caf::logger::log(caf::log::level::warning,
                             "actoralign",
                             "failed to bind compute workers to CPUs; continuing without "
                             "affinity");
          }
        }
        compute_batch(self, batch_index);
        self->mail(caf::actor_cast<caf::actor>(self), batch_index).send(state.coordinator);
      },
      [self](i64 query) {
        AA_TIME(ActorCompute);
        auto &state = self->state();
        const usize index = static_cast<usize>(query);
        state.run->encoded_results[index] =
            output::encode(state.run->writer, state.run->query_results[index]);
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
        auto written = output::can_encode(run->writer)
                           ? output::write(run->writer,
                                           SequenceId{static_cast<u32>(query)},
                                           run->encoded_results[query])
                           : output::write(run->writer, run->query_results[query]);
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
         state.next_query_to_admit < state.run->query_results.size()) {
    const usize query = state.next_query_to_admit++;
    ++state.admitted_queries;
    const BatchRange batches = state.run->query_batches[query];
    for (usize batch_index = batches.begin; batch_index < batches.end; ++batch_index) {
      state.pending_batches.push_back(batch_index);
    }
  }
}

void dispatch(caf::event_based_actor *self, Coordinator &state) {
  while (!state.failed && !state.pending_batches.empty() && !state.idle_workers.empty()) {
    const caf::actor compute = std::move(state.idle_workers.back());
    state.idle_workers.pop_back();
    const usize batch_index = state.pending_batches.front();
    state.pending_batches.pop_front();
    self->mail(static_cast<u64>(batch_index)).send(compute);
  }
}

void write_ready(caf::event_based_actor *self, Coordinator &state) {
  const bool encoded = output::can_encode(state.run->writer);
  if (!state.failed && !state.output_busy &&
      state.next_query_to_write < state.next_query_to_admit &&
      state.run->remaining_batches[state.next_query_to_write] == 0 &&
      (!encoded || state.run->encoded_ready[state.next_query_to_write] != 0)) {
    state.output_busy = true;
    self->mail(static_cast<u64>(state.next_query_to_write)).send(state.writer);
  }
}

void close_idle(caf::event_based_actor *self, Coordinator &state) {
  for (const caf::actor &compute : state.idle_workers) {
    self->mail(caf::close_atom_v).send(compute);
    AA_ASSERT(state.workers_alive != 0, "invalid streaming worker count");
    --state.workers_alive;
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
  output::QueryResult &result = run.query_results[query];
  usize pair_count = 0;
  usize cigar_count = 0;
  const BatchRange batches = run.query_batches[query];
  for (usize batch_index = batches.begin; batch_index < batches.end; ++batch_index) {
    pair_count += run.batch_results[batch_index].pairs.size();
    cigar_count += run.batch_results[batch_index].cigar_ops.size();
  }
  result.alignments.reserve(pair_count);
  result.cigar_ops.reserve(cigar_count);
  for (usize batch_index = batches.begin; batch_index < batches.end; ++batch_index) {
    BatchResult &batch = run.batch_results[batch_index];
    const usize offset = result.cigar_ops.size();
    for (AlignedPair &pair : batch.pairs) {
      AA_ASSERT(pair.pair.query.value == query, "batch result has the wrong query id");
      pair.alignment.cigar_offset += offset;
      result.alignments.push_back({.target = pair.pair.target, .alignment = pair.alignment});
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
  const usize query_count = state.run->query_results.size();
  const usize average_batches =
      query_count == 0
          ? 1
          : std::max<usize>(1, ceil_div(state.run->batches.batches.size(), query_count));
  state.query_window = std::max<usize>(1, ceil_div(worker_count * 2, average_batches) + 1);
  state.query_window = std::min(state.query_window, query_count);

  const caf::actor coordinator_handle = caf::actor_cast<caf::actor>(self);
  state.writer = self->spawn<caf::detached>(output_worker, state.run, coordinator_handle);
  for (const u32 cpu : worker_cpus) {
    state.idle_workers.push_back(
        self->spawn<caf::detached>(compute_worker, state.run, coordinator_handle, cpu));
  }
  admit_queries(state);
  dispatch(self, state);
  write_ready(self, state);
  if (state.run->query_results.empty()) {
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
          self->mail(caf::close_atom_v).send(compute);
          AA_ASSERT(state.workers_alive != 0, "invalid streaming worker count");
          --state.workers_alive;
          complete(self);
          return;
        }

        const BatchInfo batch = state.run->batches.batches[batch_index];
        const usize query = state.run->batches.pairs[batch.pair_begin].query.value;
        AA_ASSERT(state.run->remaining_batches[query] != 0, "invalid remaining batch count");
        --state.run->remaining_batches[query];
        if (state.run->remaining_batches[query] == 0) {
          assemble_query(*state.run, query);
          if (output::can_encode(state.run->writer)) {
            self->mail(static_cast<i64>(query)).send(compute);
            dispatch(self, state);
            write_ready(self, state);
            return;
          }
        }
        state.idle_workers.push_back(compute);
        dispatch(self, state);
        write_ready(self, state);
      },
      [self](const caf::actor &compute, i64 query_value) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (state.failed) {
          self->mail(caf::close_atom_v).send(compute);
          AA_ASSERT(state.workers_alive != 0, "invalid streaming worker count");
          --state.workers_alive;
          complete(self);
          return;
        }
        const usize query = static_cast<usize>(query_value);
        state.run->encoded_ready[query] = 1;
        state.idle_workers.push_back(compute);
        dispatch(self, state);
        write_ready(self, state);
      },
      [self](caf::ok_atom, std::string error) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (!error.empty()) {
          state.error = std::move(error);
        }
        close_idle(self, state);
        complete(self);
      },
      [self](u64 query, std::string error) {
        AA_TIME(ActorCoordinator);
        auto &state = self->state();
        if (!error.empty()) {
          state.failed = true;
          state.error = std::move(error);
          close_idle(self, state);
          complete(self);
          return;
        }

        AA_ASSERT(query == state.next_query_to_write, "writer acknowledged the wrong query");
        state.run->query_results[query] = {};
        state.run->query_results[query].query = SequenceId{static_cast<u32>(query)};
        state.run->encoded_results[query] = std::string{};
        ++state.next_query_to_write;
        --state.admitted_queries;
        state.output_busy = false;
        admit_queries(state);
        dispatch(self, state);
        write_ready(self, state);
        if (state.next_query_to_write == state.run->query_results.size()) {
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
  Batches batches = make_batches(queries, targets, scoring, align_config, runtime_config);
  const usize batch_count = batches.batches.size();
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

  auto run = std::make_shared<Run>(Run{
      .queries = queries,
      .targets = targets,
      .batches = std::move(batches),
      .scoring = scoring,
      .config = align_config,
      .writer = std::move(writer),
      .batch_results = std::vector<BatchResult>(batch_count),
      .query_results = std::vector<output::QueryResult>(queries.size()),
      .encoded_results = std::vector<std::string>(queries.size()),
      .encoded_ready = std::vector<u8>(queries.size()),
      .query_batches = std::vector<BatchRange>(queries.size()),
      .remaining_batches = std::vector<usize>(queries.size()),
  });
  for (usize query = 0; query < queries.size(); ++query) {
    run->query_results[query].query = SequenceId{static_cast<u32>(query)};
    if (batch_count == 0 && output::can_encode(run->writer)) {
      run->encoded_ready[query] = 1;
    }
  }
  for (usize batch_index = 0; batch_index < run->batches.batches.size(); ++batch_index) {
    const BatchInfo info = run->batches.batches[batch_index];
    AA_ASSERT(info.pair_begin < info.pair_end && info.pair_end <= run->batches.pairs.size(),
              "alignment batch is out of bounds");
    const usize query = run->batches.pairs[info.pair_begin].query.value;
    AA_ASSERT(query < queries.size(), "query id is out of bounds");
    BatchRange &range = run->query_batches[query];
    if (run->remaining_batches[query] == 0) {
      range.begin = batch_index;
    } else {
      AA_ASSERT(range.end == batch_index, "query batches are not contiguous");
    }
    range.end = batch_index + 1;
    ++run->remaining_batches[query];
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
