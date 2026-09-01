#pragma once

#include <algorithm>
#include <array>
#include <limits>
#include <span>
#include <type_traits>

#include "align/align.h"
#include "os/os.h"

namespace actoralign {

void scalar(SequenceView query,
            std::span<const SequenceView> targets,
            const ScoreScheme &scoring,
            AlignmentMode mode,
            Arena &arena,
            std::span<AlignmentScore> output);

void striped_i16(SequenceView,
                 std::span<const SequenceView>,
                 const ScoreScheme &,
                 AlignmentMode,
                 Arena &,
                 std::span<AlignmentScore>);
void striped_i32(SequenceView,
                 std::span<const SequenceView>,
                 const ScoreScheme &,
                 AlignmentMode,
                 Arena &,
                 std::span<AlignmentScore>);
void scan_i16(SequenceView,
              std::span<const SequenceView>,
              const ScoreScheme &,
              AlignmentMode,
              Arena &,
              std::span<AlignmentScore>);
void scan_i32(SequenceView,
              std::span<const SequenceView>,
              const ScoreScheme &,
              AlignmentMode,
              Arena &,
              std::span<AlignmentScore>);
void antidiagonal_i16(SequenceView,
                      std::span<const SequenceView>,
                      const ScoreScheme &,
                      AlignmentMode,
                      Arena &,
                      std::span<AlignmentScore>);
void antidiagonal_i32(SequenceView,
                      std::span<const SequenceView>,
                      const ScoreScheme &,
                      AlignmentMode,
                      Arena &,
                      std::span<AlignmentScore>);
void interseq_i16(SequenceView,
                  std::span<const SequenceView>,
                  const ScoreScheme &,
                  AlignmentMode,
                  Arena &,
                  std::span<AlignmentScore>);
void interseq_i32(SequenceView,
                  std::span<const SequenceView>,
                  const ScoreScheme &,
                  AlignmentMode,
                  Arena &,
                  std::span<AlignmentScore>);

} // namespace actoralign

namespace actoralign::traceback_detail {

enum Trace : u8 {
  kDiagonal = 1,
  kInsertion = 2,
  kDeletion = 3,
  kInsertionExtends = 1U << 2,
  kDeletionExtends = 1U << 3,
};

enum class TraceState : u8 {
  Main,
  Insertion,
  Deletion,
};

struct TraceTable {
  const u8 *cells = nullptr;
  usize pitch = 0;
  usize cursor = 0;
  u32 query_span = 0;
  u32 target_span = 0;
};

[[nodiscard]] inline bool eligible_endpoint(AlignmentMode mode,
                                            usize query,
                                            usize target,
                                            usize query_extent,
                                            usize target_extent) noexcept {
  switch (mode) {
  case AlignmentMode::Local:
    return true;
  case AlignmentMode::Global:
    return query == query_extent && target == target_extent;
  case AlignmentMode::SemiGlobalOverlap:
    return query == query_extent || target == target_extent;
  case AlignmentMode::SemiGlobalQueryFixed:
    return query == query_extent;
  case AlignmentMode::SemiGlobalTargetFixed:
    return target == target_extent;
  }
  AA_UNREACHABLE("invalid alignment mode");
}

[[nodiscard]] inline i64 gap_boundary(const ScoreScheme &scoring, usize position) noexcept {
  if (position == 0) {
    return 0;
  }
  return static_cast<i64>(scoring.gap_open) + static_cast<i64>(position - 1) * scoring.gap_extend;
}

} // namespace actoralign::traceback_detail

namespace actoralign::kernels {

inline constexpr u8 kQueryPadKey = kBasePadding;
inline constexpr u8 kTargetPadKey = kBasePadding;
inline constexpr u8 kProfilePadKey = 15;

[[nodiscard]] constexpr u8 query_key(Base base) noexcept {
  return base.value;
}

[[nodiscard]] constexpr u8 target_key(Base base) noexcept {
  return base.value;
}

template <typename Score>
struct Candidate {
  Score score;
  u32 query_end;
  u32 target_end;
};

template <typename Score>
[[nodiscard]] constexpr bool better(const Candidate<Score> &candidate,
                                    const Candidate<Score> &current) noexcept {
  if (candidate.score != current.score) {
    return candidate.score > current.score;
  }
  if (candidate.query_end != current.query_end) {
    return candidate.query_end < current.query_end;
  }
  return candidate.target_end < current.target_end;
}

template <typename Score>
struct KernelParams {
  Score match;
  Score mismatch;
  Score open;
  Score extend;
  Score origin;
  Score neg_inf;
  Score pad_score;
  AlignmentMode mode;
  std::array<i8, 16> substitutions;

  [[nodiscard]] bool restart() const noexcept {
    return mode == AlignmentMode::Local;
  }

  [[nodiscard]] Score boundary(usize position) const noexcept {
    if (position == 0) {
      return Score{0};
    }
    return static_cast<Score>(static_cast<i64>(open) + static_cast<i64>(position - 1) * extend);
  }

  [[nodiscard]] Score query_boundary(usize position) const noexcept {
    if (restart()) {
      return origin;
    }
    if (mode == AlignmentMode::Global || mode == AlignmentMode::SemiGlobalQueryFixed) {
      return boundary(position);
    }
    return Score{0};
  }

  [[nodiscard]] Score target_boundary(usize position) const noexcept {
    if (restart()) {
      return origin;
    }
    if (mode == AlignmentMode::Global || mode == AlignmentMode::SemiGlobalTargetFixed) {
      return boundary(position);
    }
    return Score{0};
  }

  [[nodiscard]] i32 decode(Score physical) const noexcept {
    return static_cast<i32>(static_cast<i64>(physical) - static_cast<i64>(origin));
  }
};

template <typename Score>
[[nodiscard]] KernelParams<Score> make_params(const ScoreScheme &scoring, AlignmentMode mode) {
  const i16 pad = std::min({static_cast<i16>(scoring.match),
                            static_cast<i16>(scoring.mismatch),
                            static_cast<i16>(scoring.gap_open),
                            static_cast<i16>(scoring.gap_extend)});
  const bool restart = mode == AlignmentMode::Local;
  const Score origin =
      restart && std::is_same_v<Score, i16> ? std::numeric_limits<Score>::lowest() : Score{0};
  const Score neg_inf = std::is_same_v<Score, i16>   ? std::numeric_limits<Score>::lowest()
                        : std::is_same_v<Score, i32> ? static_cast<Score>(-(i32{1} << 30))
                                                     : static_cast<Score>(-(i64{1} << 60));

  KernelParams<Score> result{
      .match = static_cast<Score>(scoring.match),
      .mismatch = static_cast<Score>(scoring.mismatch),
      .open = static_cast<Score>(scoring.gap_open),
      .extend = static_cast<Score>(scoring.gap_extend),
      .origin = origin,
      .neg_inf = neg_inf,
      .pad_score = static_cast<Score>(pad),
      .mode = mode,
      .substitutions = {},
  };
  result.substitutions.fill(scoring.match);
  result.substitutions[0] = scoring.mismatch;
  return result;
}

template <typename Score>
[[nodiscard]] std::array<i8, 16 * 16> make_profiles(const KernelParams<Score> &params) noexcept {
  std::array<i8, 16 * 16> profiles{};
  for (usize lhs = 0; lhs < 15; ++lhs) {
    for (usize rhs = 0; rhs < 15; ++rhs) {
      profiles[lhs * 16 + rhs] =
          bases_compatible(Base{static_cast<u8>(lhs)}, Base{static_cast<u8>(rhs)})
              ? static_cast<i8>(params.match)
              : static_cast<i8>(params.mismatch);
    }
    profiles[lhs * 16 + kProfilePadKey] = static_cast<i8>(params.pad_score);
  }
  return profiles;
}

template <typename Score>
[[nodiscard]] AlignmentScore finish(const KernelParams<Score> &params,
                                    Candidate<Score> anywhere,
                                    Candidate<Score> query_edge,
                                    Candidate<Score> target_edge,
                                    Candidate<Score> corner) {
  Candidate<Score> selected;
  switch (params.mode) {
  case AlignmentMode::Local:
    selected = anywhere;
    break;
  case AlignmentMode::Global:
    selected = corner;
    break;
  case AlignmentMode::SemiGlobalOverlap:
    selected = better(query_edge, target_edge) ? query_edge : target_edge;
    break;
  case AlignmentMode::SemiGlobalQueryFixed:
    selected = query_edge;
    break;
  case AlignmentMode::SemiGlobalTargetFixed:
    selected = target_edge;
    break;
  }
  return {selected.query_end, selected.target_end, params.decode(selected.score)};
}

} // namespace actoralign::kernels
