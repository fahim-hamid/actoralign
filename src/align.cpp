#include "align.h"

#include <algorithm>
#include <limits>
#include <utility>

#include "hwy/per_target.h"

namespace actoralign {

bool score_fits_i16(usize query_len, usize target_len, Scoring scoring, Mode mode) {
  if (mode == Mode::Local)
    return true;
  const i64 shorter = static_cast<i64>(std::min(query_len, target_len));
  const i64 longer = static_cast<i64>(std::max(query_len, target_len));
  const i64 maximum = static_cast<i64>(scoring.match) * shorter;
  const i64 minimum = static_cast<i64>(scoring.mismatch) * shorter + 2 * scoring.gap_open +
                      static_cast<i64>(scoring.gap_extend) * longer;
  // Non-local kernels store unsigned scores biased by the lower bound and never check for
  // saturation, so the whole span, plus the final substitution add, must fit the width.
  return maximum - minimum <= std::numeric_limits<u16>::max() - scoring.match;
}

// Lane occupancy at which a batch stops paying for interseq's padding lanes: the measured
// crossover against striped on uniform_2048 batches, per width and gap model (the occupancy
// sweep in benchmarks/KERNEL-ANALYSIS.md).
constexpr double DENSE_NARROW_LINEAR = 75.0 / 128;
constexpr double DENSE_NARROW_AFFINE = 55.0 / 128;
constexpr double DENSE_WIDE_LINEAR = 0.725;
constexpr double DENSE_WIDE_AFFINE = 0.5;
// The byte pass, measured the same way at the byte width (the length sweep in
// benchmarks/KERNEL-ANALYSIS.md): interseq's full byte batch beats striped's byte stripes by
// a few percent on long queries and by half on short ones, where the stripe's per-column cost
// dominates, so the crossover sits lower for short queries.
constexpr usize BYTE_SHORT_ROWS = 512;
constexpr double DENSE_BYTES_SHORT = 0.7;
constexpr double DENSE_BYTES = 0.9;

usize batch_width(bool narrow) {
  return 2 * hwy::VectorBytes() / (narrow ? sizeof(i16) : sizeof(i32));
}

// Lane occupancy of a batch: the targets' bases over the cells of the chains they fill, each
// chain `lanes` targets wide and as long as the longest target.
static double batch_occupancy(usize target_count,
                              usize target_extent,
                              usize target_bases,
                              usize lanes) {
  const usize physical = align_up(target_count, lanes);
  return static_cast<double>(target_bases) / (static_cast<double>(physical) * target_extent);
}

BatchKernels kernel_select(usize query_len,
                           usize target_count,
                           usize target_extent,
                           usize target_bases,
                           Scoring scoring,
                           Mode mode) {
  const bool narrow = score_fits_i16(query_len, target_extent, scoring, mode);
  const bool linear = scoring.gap_open == scoring.gap_extend;
  const usize lanes = batch_width(narrow) / 2;
  const double occupancy = batch_occupancy(target_count, target_extent, target_bases, lanes);
  const double threshold = narrow ? (linear ? DENSE_NARROW_LINEAR : DENSE_NARROW_AFFINE)
                                  : (linear ? DENSE_WIDE_LINEAR : DENSE_WIDE_AFFINE);
  // Interseq wins every full batch; striped wins sparse ones, where interseq pays for its
  // padding lanes, except with affine gaps outside local mode, where striped's lazy-F cost
  // outweighs the padding.
  const bool dense = occupancy >= threshold;
  const bool sparse_affine = !linear && mode != Mode::Local;
  const Kernel wide = dense || sparse_affine ? Kernel::Interseq : Kernel::Striped;
  // The byte chains hold twice the targets, so a batch that fills the 16-bit chains half
  // fills them, and striped takes the byte pass of every batch but a full one.
  const double byte_occupancy =
      batch_occupancy(target_count, target_extent, target_bases, 2 * lanes);
  const double byte_threshold = query_len <= BYTE_SHORT_ROWS ? DENSE_BYTES_SHORT : DENSE_BYTES;
  const bool byte_dense = byte_occupancy >= byte_threshold;
  const Kernel bytes = byte_dense ? Kernel::Interseq : Kernel::Striped;
  return BatchKernels{.wide = wide, .bytes = bytes};
}

BatchPlan batch_plan_make(const SeqStore &queries,
                          const SeqStore &targets,
                          Scoring scoring,
                          AlignConfig config) {
  BatchPlan plan;
  plan.order.resize(seq_count(targets));
  for (usize target = 0; target < plan.order.size(); ++target)
    plan.order[target] = SeqId{static_cast<u32>(target)};
  std::ranges::sort(plan.order, [&](SeqId lhs, SeqId rhs) {
    const usize lhs_len = seq_get(targets, lhs).size();
    const usize rhs_len = seq_get(targets, rhs).size();
    return lhs_len != rhs_len ? lhs_len > rhs_len : lhs.value < rhs.value;
  });
  const auto length_at = [&](usize position) {
    return seq_get(targets, plan.order[position]).size();
  };
  for (usize query_index = 0; query_index < seq_count(queries); ++query_index) {
    const SeqId query{static_cast<u32>(query_index)};
    const usize query_len = seq_get(queries, query).size();
    for (usize begin = 0; begin < plan.order.size();) {
      const usize longest = length_at(begin);
      const bool narrow = score_fits_i16(query_len, longest, scoring, config.mode);
      usize width = batch_width(narrow);
      // Local batches start in bytes, twice the lanes (see score_batch).
      if (config.mode == Mode::Local && narrow)
        width *= 2;
      if (config.max_batch != 0)
        width = std::min(width, config.max_batch);
      const usize end = std::min(plan.order.size(), begin + width);
      plan.batches.push_back({query, config.kernel, begin, end});
      begin = end;
    }
    plan.query_offsets.push_back(plan.batches.size());
  }
  return plan;
}

AlignResult batch_merge(std::span<AlignResult> results) {
  AlignResult merged = std::exchange(results.front(), AlignResult{});
  for (AlignResult &result : results.subspan(1)) {
    const usize offset = merged.cigar.size();
    for (Hit hit : result.hits) {
      hit.alignment.cigar_offset += offset;
      merged.hits.push_back(hit);
    }
    merged.cigar.insert(merged.cigar.end(), result.cigar.begin(), result.cigar.end());
    result = {};
  }
  std::ranges::sort(merged.hits, [](const Hit &lhs, const Hit &rhs) {
    return lhs.alignment.score != rhs.alignment.score ? lhs.alignment.score > rhs.alignment.score
                                                      : lhs.target.value < rhs.target.value;
  });
  return merged;
}

} // namespace actoralign
