#pragma once

#include <span>
#include <vector>

#include "arena.h"
#include "base.h"
#include "cigar.h"
#include "score.h"

namespace actoralign {

enum class Gaps {
  Linear,
  Affine,
};

enum class AlignFlags : u32 {
  Local = 0,
  RequireQueryBegin = 1U << 0,
  RequireQueryEnd = 1U << 1,
  RequireTargetBegin = 1U << 2,
  RequireTargetEnd = 1U << 3,
  Global = (1U << 0) | (1U << 1) | (1U << 2) | (1U << 3),
};

[[nodiscard]] constexpr AlignFlags operator|(AlignFlags lhs,
                                             AlignFlags rhs) noexcept {
  return static_cast<AlignFlags>(static_cast<u32>(lhs) | static_cast<u32>(rhs));
}

[[nodiscard]] constexpr AlignFlags operator&(AlignFlags lhs,
                                             AlignFlags rhs) noexcept {
  return static_cast<AlignFlags>(static_cast<u32>(lhs) & static_cast<u32>(rhs));
}

constexpr AlignFlags &operator|=(AlignFlags &lhs, AlignFlags rhs) noexcept {
  return lhs = lhs | rhs;
}

[[nodiscard]] constexpr bool has_flag(AlignFlags flags,
                                      AlignFlags flag) noexcept {
  return (flags & flag) == flag;
}

struct Alignment {
  u32 query_begin;
  u32 query_end;
  u32 target_begin;
  u32 target_end;

  i32 score;

  usize cigar_offset;
  usize cigar_count;
};

struct AlignResult {
  std::vector<Alignment> alignments;
  std::vector<CigarOp> cigar_ops;
};

AlignResult align(std::span<const SequencePair> pairs,
                  const ScoreScheme &scoring, AlignFlags flags, Arena &arena);

} // namespace actoralign
