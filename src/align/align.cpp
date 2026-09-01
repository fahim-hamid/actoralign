#include "align/align.h"

#include <tracy/Tracy.hpp>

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
  case AlignmentKernel::Scalar: {
    ZoneScopedN("kernel.scalar");
    return scalar(query, targets, scoring, mode, arena, output);
  }
  case AlignmentKernel::Striped: {
    ZoneScopedN("kernel.striped");
    return striped_i32(query, targets, scoring, mode, arena, output);
  }
  case AlignmentKernel::Scan: {
    ZoneScopedN("kernel.scan");
    return scan_i32(query, targets, scoring, mode, arena, output);
  }
  case AlignmentKernel::Antidiagonal: {
    ZoneScopedN("kernel.antidiagonal");
    return antidiagonal_i32(query, targets, scoring, mode, arena, output);
  }
  case AlignmentKernel::Interseq: {
    ZoneScopedN("kernel.interseq");
    return interseq_i32(query, targets, scoring, mode, arena, output);
  }
  case AlignmentKernel::Automatic:
    break;
  }

  AA_UNREACHABLE("invalid alignment kernel");
}

} // namespace actoralign
