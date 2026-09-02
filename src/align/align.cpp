#include "align/align.h"

#include "align/internal.h"

namespace actoralign {

i8 ScoreScheme::score(Base lhs, Base rhs) const noexcept {
  return bases_compatible(lhs, rhs) ? match : mismatch;
}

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
    return striped_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Scan:
    return scan_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Antidiagonal:
    return antidiagonal_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Interseq:
    return interseq_i32(query, targets, scoring, mode, arena, output);
  case AlignmentKernel::Automatic:
    break;
  }

  AA_UNREACHABLE("invalid alignment kernel");
}

} // namespace actoralign
