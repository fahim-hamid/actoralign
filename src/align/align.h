#pragma once

#include <span>
#include <vector>

#include "base.h"

namespace actoralign {

class Arena;

struct Base {
  u8 value;
};

static_assert(sizeof(Base) == sizeof(u8));

inline constexpr u8 kBaseMask = 0x0f;
inline constexpr u8 kBasePadding = 0x80;
inline constexpr u8 kInvalidBase = 0xff;

[[nodiscard]] constexpr Base iupac_base(unsigned char character) noexcept {
  switch (character | 0x20) {
  case 'a':
    return {0x1};
  case 'c':
    return {0x2};
  case 'm':
    return {0x3};
  case 'g':
    return {0x4};
  case 'r':
    return {0x5};
  case 's':
    return {0x6};
  case 'v':
    return {0x7};
  case 't':
  case 'u':
    return {0x8};
  case 'w':
    return {0x9};
  case 'y':
    return {0xa};
  case 'h':
    return {0xb};
  case 'k':
    return {0xc};
  case 'd':
    return {0xd};
  case 'b':
    return {0xe};
  case 'n':
    return {0};
  default:
    return {kInvalidBase};
  }
}

[[nodiscard]] constexpr char iupac_character(Base base) noexcept {
  constexpr char characters[] = {
      'N', 'A', 'C', 'M', 'G', 'R', 'S', 'V', 'T', 'W', 'Y', 'H', 'K', 'D', 'B'};
  return base.value < sizeof(characters) ? characters[base.value] : '\0';
}

[[nodiscard]] constexpr bool bases_compatible(Base lhs, Base rhs) noexcept {
  return (lhs.value & rhs.value & kBaseMask) != 0;
}

[[nodiscard]] constexpr bool bases_identical(Base lhs, Base rhs) noexcept {
  return lhs.value != 0 && lhs.value == rhs.value;
}

static_assert(iupac_base('A').value == 0x1);
static_assert(iupac_base('u').value == 0x8);
static_assert(iupac_base('N').value == 0);
static_assert(iupac_base('?').value == kInvalidBase);
static_assert(iupac_character(iupac_base('B')) == 'B');

using SequenceView = std::span<const Base>;

struct SequenceId {
  u32 value;
};

struct SequenceStore {
  [[nodiscard]] usize size() const noexcept {
    return sequence_offsets.empty() ? 0 : sequence_offsets.size() - 1;
  }

  [[nodiscard]] SequenceView sequence(SequenceId id) const noexcept {
    const usize index = id.value;
    AA_ASSERT(index + 1 < sequence_offsets.size(), "sequence id is out of bounds");
    const usize begin = sequence_offsets[index];
    const usize end = sequence_offsets[index + 1];
    return SequenceView(bases).subspan(begin, end - begin);
  }

  [[nodiscard]] std::span<const char> header(SequenceId id) const noexcept {
    const usize index = id.value;
    AA_ASSERT(index + 1 < header_offsets.size(), "header id is out of bounds");
    const usize begin = header_offsets[index];
    const usize end = header_offsets[index + 1];
    return std::span<const char>(headers).subspan(begin, end - begin);
  }

  std::vector<Base> bases;
  std::vector<char> headers;
  std::vector<u32> sequence_offsets{0};
  std::vector<u32> header_offsets{0};
};

struct ScoreScheme {
  i8 match;
  i8 mismatch;
  i8 gap_open;
  i8 gap_extend;

  [[nodiscard]] i8 score(Base lhs, Base rhs) const noexcept;
};

enum class CigarKind : u8 {
  Match,
  Mismatch,
  Insertion,
  Deletion,
};

struct CigarOp {
  u32 length : 30;
  CigarKind kind : 2;
};

static_assert(sizeof(CigarOp) == sizeof(u32));

struct CigarSequence {
  std::vector<CigarOp> ops;
};

inline void push_cigar_op(CigarSequence &cigar, CigarOp op) {
  if (!cigar.ops.empty() && cigar.ops.back().kind == op.kind) {
    cigar.ops.back().length += op.length;
  } else {
    cigar.ops.push_back(op);
  }
}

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

// {} means no alignment: empty input or a scoring scheme unsupported by the kernel.
// Kernels write every requested slot and never fall back to the scalar algorithm.
struct AlignmentScore {
  u32 query_end;
  u32 target_end;
  i32 score;
};

struct TargetAlignment {
  SequenceId target;
  Alignment alignment;
};

struct AlignmentResult {
  std::vector<TargetAlignment> alignments;
  std::vector<CigarOp> cigar_ops;
};

struct Batch {
  SequenceId query;
  AlignmentKernel kernel;
  usize target_begin;
  usize target_end;
};

struct BatchPlan {
  std::vector<SequenceId> target_order;
  std::vector<Batch> batches;
  std::vector<usize> query_offsets{0};
};

[[nodiscard]] BatchPlan make_batches(const SequenceStore &queries,
                                     const SequenceStore &targets,
                                     const ScoreScheme &scoring,
                                     AlignConfig config,
                                     usize max_batch_size);

// Consumes batches from one query, with at most one alignment per target.
[[nodiscard]] AlignmentResult merge_batches(std::span<AlignmentResult> batches);

void score_batch(AlignmentKernel kernel,
                 SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output);

[[nodiscard]] bool score_fits_i16(usize query_length,
                                  usize target_length,
                                  const ScoreScheme &scoring,
                                  AlignmentMode mode) noexcept;

[[nodiscard]] usize interseq_batch_size(bool use_i16) noexcept;

// Shared policy for direct scoring and the runtime's length-sorted batches.
[[nodiscard]] AlignmentKernel select_kernel(usize query_length,
                                            usize target_count,
                                            usize target_extent,
                                            double target_bases,
                                            const ScoreScheme &scoring,
                                            AlignmentMode mode) noexcept;

} // namespace actoralign
