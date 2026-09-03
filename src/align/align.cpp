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
  if (query_length > std::numeric_limits<u16>::max() ||
      target_length > std::numeric_limits<u16>::max()) {
    return false;
  }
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

void score_batch(AlignmentKernel kernel,
                 SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output) {
  bool use_i16 = true;
  for (const SequenceView target : targets) {
    use_i16 &= score_fits_i16(query.size(), target.size(), scoring, mode);
  }

  if (kernel == AlignmentKernel::Automatic) {
    kernel = AlignmentKernel::Interseq;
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
