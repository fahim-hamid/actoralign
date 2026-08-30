#pragma once

#include "align.h"
#include "arena.h"
#include "base.h"
#include "cigar.h"

namespace actoralign {

[[nodiscard]] bool traceback(Sequence query, Sequence target,
                             AlignmentScore endpoint,
                             const ScoreScheme &scoring, AlignmentMode mode,
                             Arena &arena, Alignment &alignment,
                             CigarSequence &cigar);

}
