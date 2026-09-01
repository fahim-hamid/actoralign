#include "runtime/runtime.h"

#include <algorithm>
#include <bit>
#include <caf/all.hpp>
#include <caf/log/level.hpp>
#include <caf/logger.hpp>
#include <deque>
#include <memory>
#include <mutex>
#include <tracy/Tracy.hpp>
#include <utility>
#include <vector>

#include "align/traceback/traceback.h"
#include "os/os.h"

namespace actoralign::runtime {
namespace {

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

Batches make_batches(const SequenceStore &queries,
                     const SequenceStore &targets,
                     usize max_batch_size) {
  ZoneScopedN("runtime.make_batches");
  AA_ASSERT(max_batch_size != 0, "batch size must be greater than zero");

  Batches result;
  const usize pair_count = queries.size() * targets.size();
  result.pairs.reserve(pair_count);
  result.batches.reserve(pair_count / max_batch_size + (pair_count % max_batch_size != 0));

  for (usize query = 0; query < queries.size(); ++query) {
    for (usize target = 0; target < targets.size(); ++target) {
      result.pairs.push_back(
          {SequenceId{static_cast<u32>(query)}, SequenceId{static_cast<u32>(target)}});
    }
  }

  std::sort(result.pairs.begin(), result.pairs.end(), [&](const auto &lhs, const auto &rhs) {
    const usize lhs_query_length = queries.sequence(lhs.query).size();
    const usize lhs_target_length = targets.sequence(lhs.target).size();
    const usize rhs_query_length = queries.sequence(rhs.query).size();
    const usize rhs_target_length = targets.sequence(rhs.target).size();
    if (lhs_query_length != rhs_query_length) {
      return lhs_query_length > rhs_query_length;
    }
    if (lhs.query.value != rhs.query.value) {
      return lhs.query.value < rhs.query.value;
    }
    const int lhs_bucket = std::bit_width(lhs_target_length);
    const int rhs_bucket = std::bit_width(rhs_target_length);
    if (lhs_bucket != rhs_bucket) {
      return lhs_bucket > rhs_bucket;
    }
    if (lhs_target_length != rhs_target_length) {
      return lhs_target_length > rhs_target_length;
    }
    return lhs.target.value < rhs.target.value;
  });

  usize first_pair = 0;
  while (first_pair < result.pairs.size()) {
    const SequencePairId first = result.pairs[first_pair];
    const int target_bucket = std::bit_width(targets.sequence(first.target).size());
    usize bucket_end = first_pair + 1;
    while (bucket_end < result.pairs.size()) {
      const SequencePairId pair = result.pairs[bucket_end];
      if (pair.query.value != first.query.value ||
          std::bit_width(targets.sequence(pair.target).size()) != target_bucket) {
        break;
      }
      ++bucket_end;
    }
    while (first_pair < bucket_end) {
      const usize size = std::min(bucket_end - first_pair, max_batch_size);
      result.batches.push_back({first_pair, first_pair + size});
      first_pair += size;
    }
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
  std::vector<BatchRange> query_batches;
  std::vector<usize> remaining_batches;
};

struct Worker {
  std::shared_ptr<Run> run;
  caf::actor coordinator;
  Arena arena;
  WorkerScratch scratch;
};

void compute_batch(caf::stateful_actor<Worker> *self, usize batch_index) {
  ZoneScopedN("batch.compute");
  ZoneValue(batch_index);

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
  TracyPlot("actoralign.batch.cells", static_cast<i64>(batch_cells));
  TracyPlot("actoralign.batch.pairs", static_cast<i64>(batch_size));

  state.scratch.scores.resize(batch_size);
  {
    ZoneScopedN("kernel.score");
    ZoneValue(batch_cells);
    score_batch(state.run->config.kernel,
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
  TracyPlot("actoralign.batch.alignments", static_cast<i64>(alignment_count));
  TracyPlot("actoralign.batch.cigar_ops", static_cast<i64>(result.cigar_ops.size()));
  TracyPlot("actoralign.batch.traceback_failures", static_cast<i64>(traceback_failures));
}

caf::behavior compute_worker(caf::stateful_actor<Worker> *self,
                             std::shared_ptr<Run> run,
                             caf::actor coordinator) {
#if defined(TRACY_ENABLE)
  tracy::SetThreadName("compute");
#endif
  self->state().run = std::move(run);
  self->state().coordinator = std::move(coordinator);
  return {
      [self](u64 batch_index) {
        ZoneScopedN("actor.compute");
        ZoneValue(batch_index);
        auto &state = self->state();
        compute_batch(self, batch_index);
        self->mail(caf::actor_cast<caf::actor>(self), batch_index).send(state.coordinator);
      },
      [self](caf::close_atom) {
        self->quit();
      },
  };
}

caf::behavior output_worker(caf::event_based_actor *self,
                            const std::shared_ptr<Run> &run,
                            const caf::actor &coordinator) {
#if defined(TRACY_ENABLE)
  tracy::SetThreadName("output");
#endif
  return {
      [self, run, coordinator](u64 query) {
        ZoneScopedN("actor.output.write");
        ZoneValue(query);
        auto written = output::write(run->writer, run->query_results[query]);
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
        ZoneScopedN("actor.output.finish");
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
  if (!state.failed && !state.output_busy &&
      state.next_query_to_write < state.next_query_to_admit &&
      state.run->remaining_batches[state.next_query_to_write] == 0) {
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
  ZoneScopedN("runtime.complete");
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
  ZoneScopedN("runtime.assemble_query");
  ZoneValue(query);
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
                          usize worker_count) {
#if defined(TRACY_ENABLE)
  tracy::SetThreadName("coordinator");
#endif
  ZoneScopedN("actor.coordinator.start");
  auto &state = self->state();
  state.run = std::move(run);
  state.client = std::move(client);
  state.workers_alive = worker_count;
  state.query_window = std::max<usize>(1, worker_count * 2);

  const caf::actor coordinator_handle = caf::actor_cast<caf::actor>(self);
  state.writer = self->spawn<caf::detached>(output_worker, state.run, coordinator_handle);
  for (usize index = 0; index < worker_count; ++index) {
    state.idle_workers.push_back(
        self->spawn<caf::detached>(compute_worker, state.run, coordinator_handle));
  }
  admit_queries(state);
  dispatch(self, state);
  write_ready(self, state);
  if (state.run->query_results.empty()) {
    self->mail(caf::close_atom_v).send(state.writer);
  }

  return {
      [self](u64 query, u64 target, i32 score, u32 query_end, u32 target_end, u8 status) {
        ZoneScopedN("actor.coordinator.traceback_failure");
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
        ZoneScopedN("actor.coordinator.batch_complete");
        ZoneValue(batch_index);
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
        }
        state.idle_workers.push_back(compute);
        dispatch(self, state);
        write_ready(self, state);
      },
      [self](caf::ok_atom, std::string error) {
        ZoneScopedN("actor.coordinator.output_finish");
        auto &state = self->state();
        if (!error.empty()) {
          state.error = std::move(error);
        }
        close_idle(self, state);
        complete(self);
      },
      [self](u64 query, std::string error) {
        ZoneScopedN("actor.coordinator.output_complete");
        ZoneValue(query);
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
  ZoneScopedN("runtime.align");
  ZoneTextF("queries=%zu targets=%zu threads=%zu batch=%zu",
            queries.size(),
            targets.size(),
            runtime_config.threads,
            runtime_config.max_batch_size);
  AA_ASSERT(runtime_config.threads != 0, "runtime thread count must be greater than zero");
  AA_ASSERT(runtime_config.max_batch_size != 0, "batch size must be greater than zero");

  Batches batches = make_batches(queries, targets, runtime_config.max_batch_size);
  const usize batch_count = batches.batches.size();
  const usize worker_count = std::min(runtime_config.threads, batch_count);
  TracyPlot("actoralign.run.queries", static_cast<i64>(queries.size()));
  TracyPlot("actoralign.run.targets", static_cast<i64>(targets.size()));
  TracyPlot("actoralign.run.batches", static_cast<i64>(batch_count));
  TracyPlot("actoralign.run.workers", static_cast<i64>(worker_count));

  auto run = std::make_shared<Run>(Run{
      .queries = queries,
      .targets = targets,
      .batches = std::move(batches),
      .scoring = scoring,
      .config = align_config,
      .writer = std::move(writer),
      .batch_results = std::vector<BatchResult>(batch_count),
      .query_results = std::vector<output::QueryResult>(queries.size()),
      .query_batches = std::vector<BatchRange>(queries.size()),
      .remaining_batches = std::vector<usize>(queries.size()),
  });
  for (usize query = 0; query < queries.size(); ++query) {
    run->query_results[query].query = SequenceId{static_cast<u32>(query)};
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

  {
    ZoneScopedN("runtime.caf_init");
    initialize_caf();
  }
  caf::actor_system_config caf_config;
  caf_config.set("caf.scheduler.max-threads", 1u);
  caf_config.set("caf.logger.console.verbosity", "error");
  caf::actor_system system{caf_config};
  std::string error;
  {
    ZoneScopedN("runtime.actors");
    caf::scoped_actor client{system};
    const caf::actor client_handle = caf::actor_cast<caf::actor>(client);
    system.spawn(coordinator, run, client_handle, worker_count);
    client->receive([&](std::string result) {
      error = std::move(result);
    });
  }
  {
    ZoneScopedN("runtime.actor_shutdown");
    system.await_all_actors_done();
  }
  if (!error.empty()) {
    return std::unexpected(std::move(error));
  }
  return {};
}

} // namespace actoralign::runtime
