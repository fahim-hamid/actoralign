#pragma once

#include <vector>

#include "arena.h"
#include "base.h"
#include "batch.h"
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

enum class AlignmentKernel : u8 {
  Automatic,
  Scalar,
  Striped,
  Scan,
  Antidiagonal,
  Interseq,
};

struct AlignConfig {
  AlignmentMode mode = AlignmentMode::Local;
  AlignmentKernel kernel = AlignmentKernel::Automatic;
  i32 score_threshold = 0;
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

struct AlignedPair {
  SequencePairId pair;
  Alignment alignment;
};

struct AlignResult {
  std::vector<AlignedPair> pairs;
  std::vector<CigarOp> cigar_ops;
};

[[nodiscard]] AlignResult align(const SequenceStore &queries,
                                const SequenceStore &targets,
                                const Batches &batches,
                                const ScoreScheme &scoring,
                                AlignConfig config,
                                Arena &arena);

} // namespace actoralign
