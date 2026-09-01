#include "align.h"

#include <span>
#include <vector>

#include "kernels.h"
#include "traceback.h"

namespace actoralign {
namespace {

void score_batch(AlignmentKernel kernel,
                 SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output) {
  if (kernel == AlignmentKernel::Automatic) {
    kernel = AlignmentKernel::Interseq;
  }

  switch (kernel) {
  case AlignmentKernel::Scalar:
    return scalar(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Striped:
    return striped<i32>(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Scan:
    return scan<i32>(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Antidiagonal:
    return antidiagonal<i32>(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Interseq:
    return interseq<i32>(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Automatic:
    break;
  }

  AA_UNREACHABLE("invalid alignment kernel");
}

} // namespace

AlignResult align(const SequenceStore &queries,
                  const SequenceStore &targets,
                  const Batches &batches,
                  const ScoreScheme &scoring,
                  AlignConfig config,
                  Arena &arena) {
  AlignResult result;
  std::vector<SequenceView> batch_targets;
  std::vector<AlignmentScore> batch_scores;
  CigarSequence cigar;

  for (const BatchInfo batch : batches.batches) {
    AA_CHECK(batch.pair_begin < batch.pair_end, "alignment batch must not be empty");
    AA_CHECK(batch.pair_end <= batches.pairs.size(), "alignment batch is out of bounds");

    const SequencePairId first_pair = batches.pairs[batch.pair_begin];
    AA_CHECK(first_pair.query.value < queries.size(), "query id is out of bounds");
    const SequenceView query = queries.sequence(first_pair.query);
    const usize batch_size = batch.pair_end - batch.pair_begin;

    batch_targets.clear();
    batch_targets.reserve(batch_size);
    for (usize pair_index = batch.pair_begin; pair_index < batch.pair_end; ++pair_index) {
      const SequencePairId pair = batches.pairs[pair_index];
      AA_CHECK(pair.query.value == first_pair.query.value,
               "all alignments in a batch must share one query");
      AA_CHECK(pair.target.value < targets.size(), "target id is out of bounds");
      batch_targets.push_back(targets.sequence(pair.target));
    }

    batch_scores.resize(batch_size);
    score_batch(config.kernel, query, batch_targets, scoring, config.mode, arena, batch_scores);

    for (usize index = 0; index < batch_size; ++index) {
      const AlignmentScore endpoint = batch_scores[index];
      if (endpoint.score < config.score_threshold ||
          (config.mode == AlignmentMode::Local && endpoint.score == 0)) {
        continue;
      }

      const SequencePairId pair = batches.pairs[batch.pair_begin + index];
      Alignment alignment;
      AA_CHECK(
          traceback(
              query, batch_targets[index], endpoint, scoring, config.mode, arena, alignment, cigar),
          "traceback failed for query {} and target {}",
          pair.query.value,
          pair.target.value);

      alignment.cigar_offset = result.cigar_ops.size();
      result.cigar_ops.insert(result.cigar_ops.end(), cigar.ops.begin(), cigar.ops.end());
      result.pairs.push_back({
          .pair = pair,
          .alignment = alignment,
      });
    }
  }

  return result;
}

} // namespace actoralign
