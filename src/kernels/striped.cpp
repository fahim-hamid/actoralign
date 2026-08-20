#include "kernels/striped.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/striped.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <typename Score, Gaps gaps>
[[nodiscard]] HWY_INLINE usize
striped_size_target(Sequence query, const ScoreScheme &scoring) noexcept {
  const hn::ScalableTag<Score> d;
  const usize lanes = hn::Lanes(d);
  const usize segments = (query.size() + lanes - 1) / lanes;
  return (static_cast<usize>(scoring.alphabet_size) +
          (gaps == Gaps::Affine ? 3 : 2)) *
         segments * lanes;
}

template <typename Score, bool Affine>
HWY_INLINE void sweep_segment(usize segment, usize lanes, usize valid,
                              const Score *HWY_RESTRICT substitutions,
                              const Score *HWY_RESTRICT previous,
                              Score *HWY_RESTRICT current,
                              Score *HWY_RESTRICT gap_state,
                              hn::Vec<hn::ScalableTag<Score>> gap_open,
                              hn::Vec<hn::ScalableTag<Score>> gap_extend,
                              hn::Vec<hn::ScalableTag<Score>> negative,
                              hn::Vec<hn::ScalableTag<Score>> &diagonal,
                              hn::Vec<hn::ScalableTag<Score>> &insertion,
                              hn::Vec<hn::ScalableTag<Score>> &score) noexcept {
  const hn::ScalableTag<Score> d;
  const usize offset = segment * lanes;
  const auto north = hn::LoadU(d, previous + offset);
  const auto diagonal_score =
      hn::SaturatedAdd(diagonal, hn::LoadU(d, substitutions + offset));
  auto target_gap = hn::SaturatedAdd(north, gap_open);
  if constexpr (Affine) {
    target_gap =
        hn::Max(target_gap,
                hn::SaturatedAdd(hn::LoadU(d, gap_state + offset), gap_extend));
    hn::StoreU(target_gap, d, gap_state + offset);
  }
  score = hn::Max(diagonal_score, target_gap);
  score = hn::Max(score, insertion);
  if (valid != lanes) {
    score = hn::IfThenElse(hn::FirstN(d, valid), score, negative);
  }
  hn::StoreU(score, d, current + offset);
  if constexpr (Affine) {
    insertion = hn::Max(hn::SaturatedAdd(score, gap_open),
                        hn::SaturatedAdd(insertion, gap_extend));
  } else {
    insertion = hn::SaturatedAdd(score, gap_open);
  }
  diagonal = north;
}

template <typename Score, bool Affine>
[[nodiscard]] HWY_INLINE bool
correct_segment(usize segment, usize lanes, usize valid,
                Score *HWY_RESTRICT current,
                hn::Vec<hn::ScalableTag<Score>> gap_open,
                hn::Vec<hn::ScalableTag<Score>> gap_extend,
                hn::Vec<hn::ScalableTag<Score>> &insertion,
                hn::Vec<hn::ScalableTag<Score>> &score) noexcept {
  const hn::ScalableTag<Score> d;
  Score *const address = current + segment * lanes;
  const auto stored = hn::LoadU(d, address);
  auto improved = hn::Gt(insertion, stored);
  if (valid != lanes) {
    improved = hn::And(improved, hn::FirstN(d, valid));
  }
  const bool any_improved = !hn::AllFalse(d, improved);
  if constexpr (!Affine) {
    if (!any_improved) {
      return false;
    }
  }
  if (any_improved) {
    score = hn::IfThenElse(improved, insertion, stored);
    hn::StoreU(score, d, address);
  } else {
    score = stored;
  }
  if constexpr (Affine) {
    const auto extended = hn::SaturatedAdd(insertion, gap_extend);
    const auto opened = hn::SaturatedAdd(score, gap_open);
    auto propagate = hn::Gt(extended, opened);
    insertion = hn::Max(extended, opened);
    if (valid != lanes) {
      propagate = hn::And(propagate, hn::FirstN(d, valid));
    }
    return !hn::AllFalse(d, propagate);
  } else {
    insertion = hn::SaturatedAdd(insertion, gap_open);
    return any_improved;
  }
}

template <typename Score, Gaps gaps>
void striped_kernel(Sequence query, std::span<const Sequence> targets,
                    const ScoreScheme &scoring, std::span<Score> workspace,
                    std::span<i32> output_scores, AlignFlags flags) {
  constexpr bool Affine = gaps == Gaps::Affine;
  const hn::ScalableTag<Score> d;
  using V = hn::Vec<decltype(d)>;
  const usize lanes = hn::Lanes(d);
  const usize segments = (query.size() + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize last_lane_base = (lanes - 1) * segments;
  const usize full_segments =
      query.size() > last_lane_base
          ? std::min(segments, query.size() - last_lane_base)
          : 0;
  const usize bottom_index = query.size() - 1;
  const usize bottom_segment = bottom_index % segments;
  const usize bottom_lane = bottom_index / segments;
  auto profile =
      workspace.first(static_cast<usize>(scoring.alphabet_size) * values);
  auto previous = workspace.subspan(profile.size(), values);
  auto current = workspace.subspan(profile.size() + values, values);
  auto gap_state =
      workspace.subspan(profile.size() + 2 * values, Affine ? values : 0);
  for (usize target_symbol = 0; target_symbol < scoring.alphabet_size;
       ++target_symbol) {
    for (usize segment = 0; segment < segments; ++segment) {
      for (usize lane = 0; lane < lanes; ++lane) {
        const usize query_index = lane * segments + segment;
        const usize index = target_symbol * values + segment * lanes + lane;
        profile[index] =
            query_index < query.size()
                ? static_cast<Score>(
                      scoring
                          .matrix[static_cast<usize>(query[query_index].val) *
                                      scoring.alphabet_size +
                                  target_symbol])
                : Score{0};
      }
    }
  }

  const bool restart = !has_flag(flags, AlignFlags::RequireQueryBegin) &&
                       !has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool track_best = !has_flag(flags, AlignFlags::RequireQueryEnd) &&
                          !has_flag(flags, AlignFlags::RequireTargetEnd);
  const bool require_query_begin =
      has_flag(flags, AlignFlags::RequireQueryBegin);
  const bool require_query_end = has_flag(flags, AlignFlags::RequireQueryEnd);
  const bool require_target_begin =
      has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool require_target_end = has_flag(flags, AlignFlags::RequireTargetEnd);
  const Score scalar_open = static_cast<Score>(scoring.gap_open);
  const Score scalar_extend = static_cast<Score>(scoring.gap_extend);
  const auto boundary = [&](usize position, bool required) {
    if (!required || position == 0) {
      return Score{0};
    }
    if constexpr (Affine) {
      return static_cast<Score>(static_cast<i64>(scalar_open) +
                                static_cast<i64>(position - 1) * scalar_extend);
    }
    return static_cast<Score>(static_cast<i64>(position) * scalar_open);
  };
  const Score origin =
      restart ? std::numeric_limits<Score>::lowest() : Score{0};
  const V gap_open = hn::Set(d, scalar_open);
  const V gap_extend = hn::Set(d, scalar_extend);
  const V encoded_zero = hn::Set(d, origin);
  const V negative = hn::Set(d, std::numeric_limits<Score>::lowest());

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const Sequence target = targets[target_index];
    std::fill(current.begin(), current.end(),
              std::numeric_limits<Score>::lowest());
    for (usize lane = 0; lane < lanes; ++lane) {
      for (usize segment = 0; segment < segments; ++segment) {
        const usize query_index = lane * segments + segment;
        if (query_index >= query.size()) {
          break;
        }
        current[segment * lanes + lane] =
            restart ? origin : boundary(query_index + 1, require_query_begin);
      }
    }
    if constexpr (Affine) {
      std::fill(gap_state.begin(), gap_state.end(),
                std::numeric_limits<Score>::lowest());
    }

    V best = encoded_zero;
    Score bottom = current[bottom_segment * lanes + bottom_lane];
    for (usize target_position = 1; target_position <= target.size();
         ++target_position) {
      std::swap(previous, current);
      V diagonal = hn::Slide1Up(
          d, hn::LoadU(d, previous.data() + (segments - 1) * lanes));
      diagonal = hn::InsertLane(
          diagonal, 0,
          restart ? origin
                  : boundary(target_position - 1, require_target_begin));
      const Score top =
          restart ? origin : boundary(target_position, require_target_begin);
      const i64 insertion_value =
          static_cast<i64>(top) + static_cast<i64>(scalar_open);
      V insertion = hn::InsertLane(
          negative, 0,
          static_cast<Score>(std::clamp<i64>(
              insertion_value, std::numeric_limits<Score>::lowest(),
              std::numeric_limits<Score>::max())));
      V score = negative;
      const Score *const substitutions =
          profile.data() +
          static_cast<usize>(target[target_position - 1].val) * values;

      HWY_UNROLL(8)
      for (usize segment = 0; segment < full_segments; ++segment) {
        sweep_segment<Score, Affine>(segment, lanes, lanes, substitutions,
                                     previous.data(), current.data(),
                                     gap_state.data(), gap_open, gap_extend,
                                     negative, diagonal, insertion, score);
        if (track_best) {
          best = hn::Max(best, score);
        }
      }
      for (usize segment = full_segments; segment < segments; ++segment) {
        const usize valid =
            segment < query.size()
                ? std::min(lanes, (query.size() - 1 - segment) / segments + 1)
                : 0;
        sweep_segment<Score, Affine>(segment, lanes, valid, substitutions,
                                     previous.data(), current.data(),
                                     gap_state.data(), gap_open, gap_extend,
                                     negative, diagonal, insertion, score);
        if (track_best) {
          best = hn::Max(best, score);
        }
      }

      for (usize pass = 1; pass < lanes; ++pass) {
        insertion = hn::Slide1Up(d, insertion);
        insertion =
            hn::InsertLane(insertion, 0, std::numeric_limits<Score>::lowest());
        bool propagate = true;
        for (usize segment = 0; propagate && segment < full_segments;
             ++segment) {
          propagate = correct_segment<Score, Affine>(
              segment, lanes, lanes, current.data(), gap_open, gap_extend,
              insertion, score);
          if (track_best) {
            best = hn::Max(best, score);
          }
        }
        for (usize segment = full_segments; propagate && segment < segments;
             ++segment) {
          const usize valid =
              segment < query.size()
                  ? std::min(lanes, (query.size() - 1 - segment) / segments + 1)
                  : 0;
          propagate = correct_segment<Score, Affine>(
              segment, lanes, valid, current.data(), gap_open, gap_extend,
              insertion, score);
          if (track_best) {
            best = hn::Max(best, score);
          }
        }
        if (!propagate) {
          break;
        }
      }

      if (require_query_end && !require_target_end) {
        bottom =
            std::max(bottom, current[bottom_segment * lanes + bottom_lane]);
      }
    }

    Score physical;
    if (track_best) {
      physical = hn::ReduceMax(d, best);
    } else if (require_query_end && require_target_end) {
      physical = current[bottom_segment * lanes + bottom_lane];
    } else if (require_query_end) {
      physical = bottom;
    } else {
      Score right =
          restart ? origin : boundary(target.size(), require_target_begin);
      for (usize lane = 0; lane < lanes; ++lane) {
        for (usize segment = 0; segment < segments; ++segment) {
          const usize query_index = lane * segments + segment;
          if (query_index >= query.size()) {
            break;
          }
          right = std::max(right, current[segment * lanes + lane]);
        }
      }
      physical = right;
    }
    output_scores[target_index] =
        static_cast<i32>(static_cast<i64>(physical) - static_cast<i64>(origin));
  }
}

usize striped_i16_linear_size_target(Sequence query,
                                     const ScoreScheme &scoring) {
  return striped_size_target<i16, Gaps::Linear>(query, scoring);
}

usize striped_i16_affine_size_target(Sequence query,
                                     const ScoreScheme &scoring) {
  return striped_size_target<i16, Gaps::Affine>(query, scoring);
}

usize striped_i32_linear_size_target(Sequence query,
                                     const ScoreScheme &scoring) {
  return striped_size_target<i32, Gaps::Linear>(query, scoring);
}

usize striped_i32_affine_size_target(Sequence query,
                                     const ScoreScheme &scoring) {
  return striped_size_target<i32, Gaps::Affine>(query, scoring);
}

void striped_i16_linear_target(Sequence query,
                               std::span<const Sequence> targets,
                               const ScoreScheme &scoring,
                               std::span<i16> workspace,
                               std::span<i32> output_scores, AlignFlags flags) {
  striped_kernel<i16, Gaps::Linear>(query, targets, scoring, workspace,
                                    output_scores, flags);
}

void striped_i16_affine_target(Sequence query,
                               std::span<const Sequence> targets,
                               const ScoreScheme &scoring,
                               std::span<i16> workspace,
                               std::span<i32> output_scores, AlignFlags flags) {
  striped_kernel<i16, Gaps::Affine>(query, targets, scoring, workspace,
                                    output_scores, flags);
}

void striped_i32_linear_target(Sequence query,
                               std::span<const Sequence> targets,
                               const ScoreScheme &scoring,
                               std::span<i32> workspace,
                               std::span<i32> output_scores, AlignFlags flags) {
  striped_kernel<i32, Gaps::Linear>(query, targets, scoring, workspace,
                                    output_scores, flags);
}

void striped_i32_affine_target(Sequence query,
                               std::span<const Sequence> targets,
                               const ScoreScheme &scoring,
                               std::span<i32> workspace,
                               std::span<i32> output_scores, AlignFlags flags) {
  striped_kernel<i32, Gaps::Affine>(query, targets, scoring, workspace,
                                    output_scores, flags);
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {

HWY_EXPORT(striped_i16_linear_size_target);
HWY_EXPORT(striped_i16_affine_size_target);
HWY_EXPORT(striped_i32_linear_size_target);
HWY_EXPORT(striped_i32_affine_size_target);
HWY_EXPORT(striped_i16_linear_target);
HWY_EXPORT(striped_i16_affine_target);
HWY_EXPORT(striped_i32_linear_target);
HWY_EXPORT(striped_i32_affine_target);

template <typename Score, Gaps gaps>
usize striped_size(Sequence query, const ScoreScheme &scoring) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(striped_i16_affine_size_target)(query,
                                                                  scoring);
    } else {
      return HWY_DYNAMIC_DISPATCH(striped_i16_linear_size_target)(query,
                                                                  scoring);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(striped_i32_affine_size_target)(query,
                                                                  scoring);
    } else {
      return HWY_DYNAMIC_DISPATCH(striped_i32_linear_size_target)(query,
                                                                  scoring);
    }
  }
}

template <typename Score, Gaps gaps>
void striped(Sequence query, std::span<const Sequence> targets,
             const ScoreScheme &scoring, std::span<Score> workspace,
             std::span<i32> output_scores, AlignFlags flags) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(striped_i16_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(striped_i16_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(striped_i32_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(striped_i32_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  }
}

template usize striped_size<i16, Gaps::Linear>(Sequence, const ScoreScheme &);
template usize striped_size<i16, Gaps::Affine>(Sequence, const ScoreScheme &);
template usize striped_size<i32, Gaps::Linear>(Sequence, const ScoreScheme &);
template usize striped_size<i32, Gaps::Affine>(Sequence, const ScoreScheme &);

template void striped<i16, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                         const ScoreScheme &, std::span<i16>,
                                         std::span<i32>, AlignFlags);
template void striped<i16, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                         const ScoreScheme &, std::span<i16>,
                                         std::span<i32>, AlignFlags);
template void striped<i32, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                         const ScoreScheme &, std::span<i32>,
                                         std::span<i32>, AlignFlags);
template void striped<i32, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                         const ScoreScheme &, std::span<i32>,
                                         std::span<i32>, AlignFlags);

} // namespace actoralign
#endif
