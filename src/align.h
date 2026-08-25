#pragma once

#include <span>
#include <vector>

#include "arena.h"
#include "base.h"
#include "cigar.h"
#include "score.h"

namespace actoralign {

enum class AlignmentMode : u8 {
  // Interior restart, free boundaries, best cell anywhere.
  Local,
  // Penalized query/target boundaries, bottom-right endpoint.
  Global,
  // Free boundaries without restart, best query or target end edge.
  SemiGlobalOverlap,
  // The entire query is fixed; target prefix and suffix are free.
  SemiGlobalQueryFixed,
  // The entire target is fixed; query prefix and suffix are free.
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

// The score and DP endpoint selected by a scoring kernel. Coordinates are
// half-open sequence offsets: (0, 0) is the empty alignment and
// (query.size(), target.size()) is the global endpoint.
struct AlignmentScore {
  u32 query_end;
  u32 target_end;
  i32 score;
};

struct AlignResult {
  std::vector<Alignment> alignments;
  std::vector<CigarOp> cigar_ops;
};

AlignResult align(std::span<const SequencePair> pairs,
                  const ScoreScheme &scoring, AlignmentMode mode, Arena &arena);

} // namespace actoralign
