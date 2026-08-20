#include "kernels/antidiagonal.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/antidiagonal.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <typename Score, Gaps gaps>
[[nodiscard]] usize
antidiagonal_size_target(Sequence query,
                         std::span<const Sequence> targets) noexcept {
  usize maximum_target = 0;
  for (const Sequence target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  const hn::ScalableTag<Score> d;
  const usize lanes = hn::Lanes(d);
  const usize score_values = query.size() + lanes + 1;
  const usize symbol_bytes = query.size() + maximum_target + 2 * lanes;
  const usize score_rows = gaps == Gaps::Affine ? 7 : 3;
  return score_rows * score_values +
         (symbol_bytes + sizeof(Score) - 1) / sizeof(Score);
}

template <typename Score, bool Affine>
HWY_INLINE void sweep_block(usize query_position, usize reversed_begin,
                            usize active, const u8 *HWY_RESTRICT query_symbols,
                            const u8 *HWY_RESTRICT reversed_target,
                            const Score *HWY_RESTRICT diagonal_minus_two,
                            const Score *HWY_RESTRICT diagonal_minus_one,
                            Score *HWY_RESTRICT diagonal_current,
                            const Score *HWY_RESTRICT target_gap_previous,
                            Score *HWY_RESTRICT target_gap_current,
                            const Score *HWY_RESTRICT query_gap_previous,
                            Score *HWY_RESTRICT query_gap_current,
                            hn::Vec<hn::ScalableTag<Score>> gap_open,
                            hn::Vec<hn::ScalableTag<Score>> gap_extend,
                            hn::Vec<hn::ScalableTag<Score>> negative,
                            hn::Vec<hn::ScalableTag<Score>> match,
                            hn::Vec<hn::ScalableTag<Score>> mismatch,
                            bool track_best,
                            hn::Vec<hn::ScalableTag<Score>> &best) noexcept {
  const hn::ScalableTag<Score> d;
  const hn::Rebind<u8, decltype(d)> d8;
  const auto query_values =
      hn::PromoteTo(d, hn::LoadU(d8, query_symbols + query_position - 1));
  const auto target_values =
      hn::PromoteTo(d, hn::LoadU(d8, reversed_target + reversed_begin));
  const auto substitution =
      hn::IfThenElse(hn::Eq(query_values, target_values), match, mismatch);
  const auto diagonal_score = hn::SaturatedAdd(
      hn::LoadU(d, diagonal_minus_two + query_position - 1), substitution);
  hn::Vec<decltype(d)> target_gap;
  hn::Vec<decltype(d)> query_gap;
  if constexpr (Affine) {
    target_gap = hn::Max(
        hn::SaturatedAdd(hn::LoadU(d, diagonal_minus_one + query_position),
                         gap_open),
        hn::SaturatedAdd(hn::LoadU(d, target_gap_previous + query_position),
                         gap_extend));
    query_gap = hn::Max(
        hn::SaturatedAdd(hn::LoadU(d, diagonal_minus_one + query_position - 1),
                         gap_open),
        hn::SaturatedAdd(hn::LoadU(d, query_gap_previous + query_position - 1),
                         gap_extend));
    hn::StoreU(target_gap, d, target_gap_current + query_position);
    hn::StoreU(query_gap, d, query_gap_current + query_position);
  } else {
    query_gap = hn::SaturatedAdd(
        hn::LoadU(d, diagonal_minus_one + query_position - 1), gap_open);
    target_gap = hn::SaturatedAdd(
        hn::LoadU(d, diagonal_minus_one + query_position), gap_open);
  }
  auto score = hn::Max(diagonal_score, hn::Max(query_gap, target_gap));
  if (active != hn::Lanes(d)) {
    score = hn::IfThenElse(hn::FirstN(d, active), score, negative);
  }
  hn::StoreU(score, d, diagonal_current + query_position);
  if (track_best) {
    best = hn::Max(best, score);
  }
}

template <typename Score, Gaps gaps>
void antidiagonal_kernel(Sequence query, std::span<const Sequence> targets,
                         const ScoreScheme &scoring, std::span<Score> workspace,
                         std::span<i32> output_scores, AlignFlags flags) {
  constexpr bool Affine = gaps == Gaps::Affine;
  const hn::ScalableTag<Score> d;
  using V = hn::Vec<decltype(d)>;
  const Score match = static_cast<Score>(scoring.matrix[0]);
  const Score mismatch = static_cast<Score>(scoring.matrix[1]);
  const usize lanes = hn::Lanes(d);
  const usize score_values = query.size() + lanes + 1;
  auto diagonal_minus_two = workspace.first(score_values);
  auto diagonal_minus_one = workspace.subspan(score_values, score_values);
  auto diagonal_current = workspace.subspan(2 * score_values, score_values);
  std::span<Score> target_gap_previous;
  std::span<Score> target_gap_current;
  std::span<Score> query_gap_previous;
  std::span<Score> query_gap_current;
  if constexpr (Affine) {
    target_gap_previous = workspace.subspan(3 * score_values, score_values);
    target_gap_current = workspace.subspan(4 * score_values, score_values);
    query_gap_previous = workspace.subspan(5 * score_values, score_values);
    query_gap_current = workspace.subspan(6 * score_values, score_values);
  }
  auto *const query_symbols = reinterpret_cast<u8 *>(
      workspace.data() + (Affine ? 7 : 3) * score_values);
  u8 *const reversed_target = query_symbols + query.size() + lanes;
  for (usize index = 0; index < query.size(); ++index) {
    query_symbols[index] = query[index].val;
  }
  std::fill(query_symbols + query.size(), query_symbols + query.size() + lanes,
            u8{0});

  const bool require_query_begin =
      has_flag(flags, AlignFlags::RequireQueryBegin);
  const bool require_query_end = has_flag(flags, AlignFlags::RequireQueryEnd);
  const bool require_target_begin =
      has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool require_target_end = has_flag(flags, AlignFlags::RequireTargetEnd);
  const bool restart = !require_query_begin && !require_target_begin;
  const bool track_best = !require_query_end && !require_target_end;
  const Score gap_open = static_cast<Score>(scoring.gap_open);
  const Score gap_extend = static_cast<Score>(scoring.gap_extend);
  const auto boundary = [&](usize position, bool required) {
    if (!required || position == 0) {
      return Score{0};
    }
    if constexpr (Affine) {
      return static_cast<Score>(static_cast<i64>(gap_open) +
                                static_cast<i64>(position - 1) * gap_extend);
    }
    return static_cast<Score>(static_cast<i64>(position) * gap_open);
  };
  const V gap_open_vector = hn::Set(d, gap_open);
  const V gap_extend_vector = hn::Set(d, gap_extend);
  const Score origin =
      restart ? std::numeric_limits<Score>::lowest() : Score{0};
  const V encoded_zero = hn::Set(d, origin);
  const V negative = hn::Set(d, std::numeric_limits<Score>::lowest());
  const V match_vector = hn::Set(d, match);
  const V mismatch_vector = hn::Set(d, mismatch);

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const Sequence target = targets[target_index];
    for (usize index = 0; index < target.size(); ++index) {
      reversed_target[index] = target[target.size() - 1 - index].val;
    }
    std::fill(reversed_target + target.size(),
              reversed_target + target.size() + lanes, u8{0});

    diagonal_minus_two[0] = origin;
    if (target.size() >= 1) {
      diagonal_minus_one[0] =
          restart ? origin : boundary(1, require_target_begin);
    }
    if (query.size() >= 1) {
      diagonal_minus_one[1] =
          restart ? origin : boundary(1, require_query_begin);
    }
    if constexpr (Affine) {
      std::fill(target_gap_previous.begin(), target_gap_previous.end(),
                std::numeric_limits<Score>::lowest());
      std::fill(target_gap_current.begin(), target_gap_current.end(),
                std::numeric_limits<Score>::lowest());
      std::fill(query_gap_previous.begin(), query_gap_previous.end(),
                std::numeric_limits<Score>::lowest());
      std::fill(query_gap_current.begin(), query_gap_current.end(),
                std::numeric_limits<Score>::lowest());
    }

    V best = encoded_zero;
    Score bottom =
        restart ? origin : boundary(query.size(), require_query_begin);
    Score right =
        restart ? origin : boundary(target.size(), require_target_begin);
    for (usize diagonal = 2; diagonal <= query.size() + target.size();
         ++diagonal) {
      if (diagonal <= target.size()) {
        diagonal_current[0] =
            restart ? origin : boundary(diagonal, require_target_begin);
        if constexpr (Affine) {
          target_gap_current[0] = std::numeric_limits<Score>::lowest();
          query_gap_current[0] = std::numeric_limits<Score>::lowest();
        }
      }
      const usize query_begin = std::max<usize>(
          1, diagonal > target.size() ? diagonal - target.size() : 1);
      const usize query_end = std::min(query.size(), diagonal - 1);
      usize query_position = query_begin;
      for (; query_position + lanes - 1 <= query_end; query_position += lanes) {
        const usize reversed_begin =
            target.size() - (diagonal - query_position);
        sweep_block<Score, Affine>(
            query_position, reversed_begin, lanes, query_symbols,
            reversed_target, diagonal_minus_two.data(),
            diagonal_minus_one.data(), diagonal_current.data(),
            target_gap_previous.data(), target_gap_current.data(),
            query_gap_previous.data(), query_gap_current.data(),
            gap_open_vector, gap_extend_vector, negative, match_vector,
            mismatch_vector, track_best, best);
      }
      if (query_position <= query_end) {
        const usize reversed_begin =
            target.size() - (diagonal - query_position);
        sweep_block<Score, Affine>(
            query_position, reversed_begin, query_end - query_position + 1,
            query_symbols, reversed_target, diagonal_minus_two.data(),
            diagonal_minus_one.data(), diagonal_current.data(),
            target_gap_previous.data(), target_gap_current.data(),
            query_gap_previous.data(), query_gap_current.data(),
            gap_open_vector, gap_extend_vector, negative, match_vector,
            mismatch_vector, track_best, best);
      }
      if (diagonal <= query.size()) {
        diagonal_current[diagonal] =
            restart ? origin : boundary(diagonal, require_query_begin);
        if constexpr (Affine) {
          target_gap_current[diagonal] = std::numeric_limits<Score>::lowest();
          query_gap_current[diagonal] = std::numeric_limits<Score>::lowest();
        }
      }

      if (require_query_end && !require_target_end &&
          diagonal >= query.size() + 1) {
        bottom = std::max(bottom, diagonal_current[query.size()]);
      }
      if (!require_query_end && require_target_end &&
          diagonal >= target.size() + 1) {
        right = std::max(right, diagonal_current[diagonal - target.size()]);
      }
      std::swap(diagonal_minus_two, diagonal_minus_one);
      std::swap(diagonal_minus_one, diagonal_current);
      if constexpr (Affine) {
        std::swap(target_gap_previous, target_gap_current);
        std::swap(query_gap_previous, query_gap_current);
      }
    }

    Score physical;
    if (track_best) {
      physical = hn::ReduceMax(d, best);
    } else if (require_query_end && require_target_end) {
      physical = diagonal_minus_one[query.size()];
    } else if (require_query_end) {
      physical = bottom;
    } else {
      physical = right;
    }
    output_scores[target_index] =
        static_cast<i32>(static_cast<i64>(physical) - static_cast<i64>(origin));
  }
}

usize antidiagonal_i16_linear_size_target(Sequence query,
                                          std::span<const Sequence> targets) {
  return antidiagonal_size_target<i16, Gaps::Linear>(query, targets);
}

usize antidiagonal_i16_affine_size_target(Sequence query,
                                          std::span<const Sequence> targets) {
  return antidiagonal_size_target<i16, Gaps::Affine>(query, targets);
}

usize antidiagonal_i32_linear_size_target(Sequence query,
                                          std::span<const Sequence> targets) {
  return antidiagonal_size_target<i32, Gaps::Linear>(query, targets);
}

usize antidiagonal_i32_affine_size_target(Sequence query,
                                          std::span<const Sequence> targets) {
  return antidiagonal_size_target<i32, Gaps::Affine>(query, targets);
}

void antidiagonal_i16_linear_target(Sequence query,
                                    std::span<const Sequence> targets,
                                    const ScoreScheme &scoring,
                                    std::span<i16> workspace,
                                    std::span<i32> output_scores,
                                    AlignFlags flags) {
  antidiagonal_kernel<i16, Gaps::Linear>(query, targets, scoring, workspace,
                                         output_scores, flags);
}

void antidiagonal_i16_affine_target(Sequence query,
                                    std::span<const Sequence> targets,
                                    const ScoreScheme &scoring,
                                    std::span<i16> workspace,
                                    std::span<i32> output_scores,
                                    AlignFlags flags) {
  antidiagonal_kernel<i16, Gaps::Affine>(query, targets, scoring, workspace,
                                         output_scores, flags);
}

void antidiagonal_i32_linear_target(Sequence query,
                                    std::span<const Sequence> targets,
                                    const ScoreScheme &scoring,
                                    std::span<i32> workspace,
                                    std::span<i32> output_scores,
                                    AlignFlags flags) {
  antidiagonal_kernel<i32, Gaps::Linear>(query, targets, scoring, workspace,
                                         output_scores, flags);
}

void antidiagonal_i32_affine_target(Sequence query,
                                    std::span<const Sequence> targets,
                                    const ScoreScheme &scoring,
                                    std::span<i32> workspace,
                                    std::span<i32> output_scores,
                                    AlignFlags flags) {
  antidiagonal_kernel<i32, Gaps::Affine>(query, targets, scoring, workspace,
                                         output_scores, flags);
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {

HWY_EXPORT(antidiagonal_i16_linear_size_target);
HWY_EXPORT(antidiagonal_i16_affine_size_target);
HWY_EXPORT(antidiagonal_i32_linear_size_target);
HWY_EXPORT(antidiagonal_i32_affine_size_target);
HWY_EXPORT(antidiagonal_i16_linear_target);
HWY_EXPORT(antidiagonal_i16_affine_target);
HWY_EXPORT(antidiagonal_i32_linear_target);
HWY_EXPORT(antidiagonal_i32_affine_target);

template <typename Score, Gaps gaps>
usize antidiagonal_size(Sequence query, std::span<const Sequence> targets) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(antidiagonal_i16_affine_size_target)(query,
                                                                       targets);
    } else {
      return HWY_DYNAMIC_DISPATCH(antidiagonal_i16_linear_size_target)(query,
                                                                       targets);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(antidiagonal_i32_affine_size_target)(query,
                                                                       targets);
    } else {
      return HWY_DYNAMIC_DISPATCH(antidiagonal_i32_linear_size_target)(query,
                                                                       targets);
    }
  }
}

template <typename Score, Gaps gaps>
void antidiagonal(Sequence query, std::span<const Sequence> targets,
                  const ScoreScheme &scoring, std::span<Score> workspace,
                  std::span<i32> output_scores, AlignFlags flags) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(antidiagonal_i16_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(antidiagonal_i16_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(antidiagonal_i32_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(antidiagonal_i32_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  }
}

template usize antidiagonal_size<i16, Gaps::Linear>(Sequence,
                                                    std::span<const Sequence>);
template usize antidiagonal_size<i16, Gaps::Affine>(Sequence,
                                                    std::span<const Sequence>);
template usize antidiagonal_size<i32, Gaps::Linear>(Sequence,
                                                    std::span<const Sequence>);
template usize antidiagonal_size<i32, Gaps::Affine>(Sequence,
                                                    std::span<const Sequence>);

template void antidiagonal<i16, Gaps::Linear>(Sequence,
                                              std::span<const Sequence>,
                                              const ScoreScheme &,
                                              std::span<i16>, std::span<i32>,
                                              AlignFlags);
template void antidiagonal<i16, Gaps::Affine>(Sequence,
                                              std::span<const Sequence>,
                                              const ScoreScheme &,
                                              std::span<i16>, std::span<i32>,
                                              AlignFlags);
template void antidiagonal<i32, Gaps::Linear>(Sequence,
                                              std::span<const Sequence>,
                                              const ScoreScheme &,
                                              std::span<i32>, std::span<i32>,
                                              AlignFlags);
template void antidiagonal<i32, Gaps::Affine>(Sequence,
                                              std::span<const Sequence>,
                                              const ScoreScheme &,
                                              std::span<i32>, std::span<i32>,
                                              AlignFlags);

} // namespace actoralign
#endif
