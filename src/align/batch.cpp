#include <algorithm>
#include <utility>

#include "align/align.h"
#include "instrument.h"

namespace actoralign {

BatchPlan make_batches(const SequenceStore &queries,
                       const SequenceStore &targets,
                       const ScoreScheme &scoring,
                       AlignConfig align_config,
                       usize max_batch_size) {
  AA_TIME(BatchBuild);

  BatchPlan result;
  result.query_offsets.reserve(queries.size() + 1);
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
        double target_bases = 0;
        for (usize target = target_begin; target < target_end; ++target) {
          target_bases += static_cast<double>(targets.sequence(result.target_order[target]).size());
        }
        kernel = select_kernel(query_length,
                               target_end - target_begin,
                               first_target_length,
                               target_bases,
                               scoring,
                               align_config.mode);
      }
      if ((kernel == AlignmentKernel::Antidiagonal || kernel == AlignmentKernel::Striped) &&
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
    result.query_offsets.push_back(result.batches.size());
  }

  return result;
}

AlignmentResult merge_batches(std::span<AlignmentResult> batches) {
  if (batches.empty()) {
    return {};
  }
  // Reuse the first batch's buffers, then append the remaining CIGAR streams.
  AlignmentResult result = std::exchange(batches.front(), AlignmentResult{});
  batches = batches.subspan(1);
  usize alignment_count = result.alignments.size();
  usize cigar_count = result.cigar_ops.size();
  for (const auto &batch : batches) {
    alignment_count += batch.alignments.size();
    cigar_count += batch.cigar_ops.size();
  }
  result.alignments.reserve(alignment_count);
  result.cigar_ops.reserve(cigar_count);
  for (auto &batch : batches) {
    const usize offset = result.cigar_ops.size();
    for (auto alignment : batch.alignments) {
      alignment.alignment.cigar_offset += offset;
      result.alignments.push_back(alignment);
    }
    result.cigar_ops.insert(result.cigar_ops.end(), batch.cigar_ops.begin(), batch.cigar_ops.end());
    batch = {};
  }
  // Planning emits each query/target pair once, so target ID breaks every tie.
  std::sort(
      result.alignments.begin(), result.alignments.end(), [](const auto &lhs, const auto &rhs) {
        return lhs.alignment.score != rhs.alignment.score
                   ? lhs.alignment.score > rhs.alignment.score
                   : lhs.target.value < rhs.target.value;
      });
  return result;
}

} // namespace actoralign
