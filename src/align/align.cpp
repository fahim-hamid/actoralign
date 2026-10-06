#include "align/align.h"

#include <algorithm>
#include <limits>

#include "align/internal.h"
#include "hwy/per_target.h"

namespace actoralign {

i8 ScoreScheme::score(Base lhs, Base rhs) const noexcept {
  return bases_compatible(lhs, rhs) ? match : mismatch;
}

bool score_fits_i16(usize query_length,
                    usize target_length,
                    const ScoreScheme &scoring,
                    AlignmentMode mode) noexcept {
  const i64 substitutions = static_cast<i64>(std::min(query_length, target_length));
  const i64 path_length = static_cast<i64>(query_length) + static_cast<i64>(target_length);
  const i64 substitution_max = std::max<i64>({0, scoring.match, scoring.mismatch});
  const i64 gap_max = std::max<i64>({0, scoring.gap_open, scoring.gap_extend});
  const i64 maximum = substitution_max * substitutions + gap_max * path_length;
  if (mode == AlignmentMode::Local) {
    return maximum <= static_cast<i64>(std::numeric_limits<u16>::max());
  }

  const i64 step_min =
      std::min<i64>({0, scoring.match, scoring.mismatch, scoring.gap_open, scoring.gap_extend});
  const i64 minimum = step_min * path_length;
  return minimum >= static_cast<i64>(std::numeric_limits<i16>::lowest()) &&
         maximum <= static_cast<i64>(std::numeric_limits<i16>::max());
}

usize interseq_batch_size(bool use_i16) noexcept {
  constexpr usize chains = 2;
  return chains * hwy::VectorBytes() / (use_i16 ? sizeof(i16) : sizeof(i32));
}

AlignmentKernel select_kernel(usize query_length,
                              usize target_count,
                              usize target_extent,
                              double target_bases,
                              const ScoreScheme &scoring,
                              AlignmentMode mode) noexcept {
  if (target_count == 0 || target_extent == 0 || query_length == 0)
    return AlignmentKernel::Interseq;
  const bool narrow = score_fits_i16(query_length, target_extent, scoring, mode);
  const bool linear = scoring.gap_open == scoring.gap_extend;
  const bool local_i16 = narrow && mode == AlignmentMode::Local && scoring.match >= 0 &&
                         scoring.mismatch <= 0 && scoring.gap_open <= scoring.gap_extend &&
                         scoring.gap_extend <= 0;
  // Richardson's AVX2 measurements favor striped for long ordinary affine
  // batches: intersequence's target-major H/F/keys exceed a private L2 here.
  // Keep the crossover restricted to the measured scoring regime. Other
  // schemes and vector widths retain the occupancy-based policy.
  if (local_i16 && hwy::VectorBytes() == 32 && scoring.match == 2 && scoring.mismatch == -1 &&
      scoring.gap_open == -5 && scoring.gap_extend == -1 && query_length >= 2048 &&
      query_length <= 32768 && target_extent >= 8192) {
    return AlignmentKernel::Striped;
  }
  // Each intersequence kernel processes one native vector at a time. The
  // batcher may group several vectors without increasing padding per vector.
  const usize width = interseq_batch_size(narrow) / 2;
  const usize physical = align_up(target_count, width);
  const double occupancy = target_bases / (static_cast<double>(physical) * target_extent);
  const double threshold = narrow ? (linear ? 0.5859375 : 0.4296875) : (linear ? 0.725 : 0.5);
  return occupancy >= threshold ? AlignmentKernel::Interseq : AlignmentKernel::Antidiagonal;
}

void score_batch(AlignmentKernel kernel,
                 SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output) {
  usize target_extent = 0;
  double target_bases = 0;
  for (const SequenceView target : targets) {
    target_extent = std::max(target_extent, target.size());
    target_bases += static_cast<double>(target.size());
  }
  const bool use_i16 = score_fits_i16(query.size(), target_extent, scoring, mode);
  if (kernel == AlignmentKernel::Automatic) {
    kernel =
        select_kernel(query.size(), targets.size(), target_extent, target_bases, scoring, mode);
  }

  switch (kernel) {
  case AlignmentKernel::Scalar:
    return scalar(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Striped:
    return use_i16 ? striped_i16(query, targets, scoring, mode, arena, output)
                   : striped_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Scan:
    return use_i16 ? scan_i16(query, targets, scoring, mode, arena, output)
                   : scan_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Antidiagonal:
    return use_i16 ? antidiagonal_i16(query, targets, scoring, mode, arena, output)
                   : antidiagonal_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Interseq:
    return use_i16 ? interseq_i16(query, targets, scoring, mode, arena, output)
                   : interseq_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Automatic:
    break;
  }

  AA_UNREACHABLE("invalid alignment kernel");
}

} // namespace actoralign
