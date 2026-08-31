#pragma once

#include <span>
#include <vector>

#include "arena.h"
#include "base.h"
#include "cigar.h"
#include "score.h"

namespace actoralign {

enum class AlignmentMode : u8 {
  Local,
  Global,
  SemiGlobalOverlap,
  SemiGlobalQueryFixed,
  SemiGlobalTargetFixed,
};

struct Alignment {
  u32 query_begin;
  u32 query_end;
  u32 target_begin;
  u32 target_end;

  i32 score;

  usize cigar_offset;
  usize cigar_count;
};

struct AlignmentScore {
  u32 query_end;
  u32 target_end;
  i32 score;
};

struct AlignResult {
  std::vector<Alignment> alignments;
  std::vector<CigarOp> cigar_ops;
};

[[nodiscard]] AlignResult align(std::span<const SequencePair> pairs,
                                const ScoreScheme &scoring,
                                AlignmentMode mode,
                                Arena &arena);

} // namespace actoralign
