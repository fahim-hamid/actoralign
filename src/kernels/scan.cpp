#include "kernels/scan.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/scan.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

inline constexpr usize kScanBlockRows = 1024;

template <typename Score, Gaps gaps>
[[nodiscard]] usize scan_size_target(Sequence query,
                                     std::span<const Sequence> targets,
                                     const ScoreScheme &scoring) noexcept {
  constexpr bool Affine = gaps == Gaps::Affine;
  usize maximum_target = 0;
  for (const Sequence target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  const hn::ScalableTag<Score> d;
  const usize lanes = hn::Lanes(d);
  const usize block_rows = std::min(query.size(), kScanBlockRows);
  const usize segments = (block_rows + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize blocks = (query.size() + kScanBlockRows - 1) / kScanBlockRows;
  const usize state_rows = Affine ? 4 : 3;
  const usize boundary_rows = blocks > 1 ? (Affine ? 2 : 1) : 0;
  return (blocks * static_cast<usize>(scoring.alphabet_size) + state_rows) *
             values +
         boundary_rows * (maximum_target + 1);
}

template <typename Score, bool Affine>
HWY_INLINE void
scan_column(usize query_length, usize lanes, usize segments,
            usize full_segments, const Score *HWY_RESTRICT substitutions,
            std::span<Score> &HWY_RESTRICT previous,
            std::span<Score> &HWY_RESTRICT current,
            std::span<Score> intermediate, std::span<Score> gap_state,
            Score scalar_open, Score scalar_extend, Score top_left, Score top,
            Score top_query_gap, Score *bottom_query_gap, bool track_best,
            hn::Vec<hn::ScalableTag<Score>> &best) noexcept {
  const hn::ScalableTag<Score> d;
  using V = hn::Vec<decltype(d)>;
  const V gap_open = hn::Set(d, scalar_open);
  const V gap_extend = hn::Set(d, scalar_extend);
  const V negative = hn::Set(d, std::numeric_limits<Score>::lowest());
  V diagonal =
      hn::Slide1Up(d, hn::LoadU(d, previous.data() + (segments - 1) * lanes));
  diagonal = hn::InsertLane(diagonal, 0, top_left);
  V query_gap;
  if constexpr (Affine) {
    query_gap = hn::InsertLane(negative, 0, top_query_gap);
  } else {
    query_gap = hn::InsertLane(negative, 0, top);
  }
  const auto first_pass = [&](usize segment, usize valid, V diagonal) {
    const usize offset = segment * lanes;
    const V north = hn::LoadU(d, previous.data() + offset);
    const V diagonal_score =
        hn::SaturatedAdd(diagonal, hn::LoadU(d, substitutions + offset));
    V target_gap = hn::SaturatedAdd(north, gap_open);
    if constexpr (Affine) {
      target_gap = hn::Max(
          target_gap, hn::SaturatedAdd(hn::LoadU(d, gap_state.data() + offset),
                                       gap_extend));
      hn::StoreU(target_gap, d, gap_state.data() + offset);
    }
    V result = hn::Max(diagonal_score, target_gap);
    if constexpr (Affine) {
      result = hn::Max(result, query_gap);
      query_gap = hn::Max(hn::SaturatedAdd(result, gap_open),
                          hn::SaturatedAdd(query_gap, gap_extend));
    } else {
      result = hn::Max(result, hn::SaturatedAdd(query_gap, gap_open));
      query_gap = result;
    }
    if (valid != lanes) {
      result = hn::IfThenElse(hn::FirstN(d, valid), result, negative);
    }
    hn::StoreU(result, d, intermediate.data() + offset);
    return result;
  };

  V score = negative;
  for (usize segment = 0; segment < full_segments; ++segment) {
    const V north = hn::LoadU(d, previous.data() + segment * lanes);
    score = first_pass(segment, lanes, diagonal);
    diagonal = north;
  }
  for (usize segment = full_segments; segment < segments; ++segment) {
    const V north = hn::LoadU(d, previous.data() + segment * lanes);
    const usize valid =
        segment < query_length
            ? std::min(lanes, (query_length - 1 - segment) / segments + 1)
            : 0;
    score = first_pass(segment, valid, diagonal);
    diagonal = north;
  }

  V endpoints = Affine ? query_gap : score;
  for (usize distance = 1; distance < lanes; distance *= 2) {
    V shifted = hn::SlideUpLanes(d, endpoints, distance);
    shifted = hn::IfThenElse(hn::FirstN(d, distance), negative, shifted);
    const i64 cells = static_cast<i64>(segments * distance);
    const i64 scalar_gap = Affine ? static_cast<i64>(scalar_extend)
                                  : static_cast<i64>(scalar_open);
    const Score penalty = static_cast<Score>(std::clamp<i64>(
        scalar_gap * cells, std::numeric_limits<Score>::lowest(),
        std::numeric_limits<Score>::max()));
    endpoints =
        hn::Max(endpoints, hn::SaturatedAdd(shifted, hn::Set(d, penalty)));
  }

  V carry = hn::Slide1Up(d, endpoints);
  carry = hn::InsertLane(carry, 0, std::numeric_limits<Score>::lowest());
  const auto second_pass = [&](usize segment, usize valid) {
    if constexpr (!Affine) {
      carry = hn::SaturatedAdd(carry, gap_open);
    }
    const usize offset = segment * lanes;
    V result = hn::Max(hn::LoadU(d, intermediate.data() + offset), carry);
    if (valid != lanes) {
      result = hn::IfThenElse(hn::FirstN(d, valid), result, negative);
    }
    hn::StoreU(result, d, current.data() + offset);
    if constexpr (Affine) {
      carry = hn::Max(hn::SaturatedAdd(result, gap_open),
                      hn::SaturatedAdd(carry, gap_extend));
    } else {
      carry = result;
    }
    return result;
  };
  for (usize segment = 0; segment < full_segments; ++segment) {
    score = second_pass(segment, lanes);
    if (track_best) {
      best = hn::Max(best, score);
    }
    if constexpr (Affine) {
      const usize bottom_index = query_length - 1;
      if (bottom_query_gap != nullptr && segment == bottom_index % segments) {
        *bottom_query_gap = hn::ExtractLane(carry, bottom_index / segments);
      }
    }
  }
  for (usize segment = full_segments; segment < segments; ++segment) {
    const usize valid =
        segment < query_length
            ? std::min(lanes, (query_length - 1 - segment) / segments + 1)
            : 0;
    score = second_pass(segment, valid);
    if (track_best) {
      best = hn::Max(best, score);
    }
    if constexpr (Affine) {
      const usize bottom_index = query_length - 1;
      if (bottom_query_gap != nullptr && segment == bottom_index % segments) {
        *bottom_query_gap = hn::ExtractLane(carry, bottom_index / segments);
      }
    }
  }
  std::swap(previous, current);
}

template <typename Score, Gaps gaps>
void scan_kernel(Sequence query, std::span<const Sequence> targets,
                 const ScoreScheme &scoring, std::span<Score> workspace,
                 std::span<i32> output_scores, AlignFlags flags) {
  constexpr bool Affine = gaps == Gaps::Affine;
  const hn::ScalableTag<Score> d;
  using V = hn::Vec<decltype(d)>;
  const usize lanes = hn::Lanes(d);
  const usize block_rows = std::min(query.size(), kScanBlockRows);
  const usize segments = (block_rows + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize blocks = (query.size() + kScanBlockRows - 1) / kScanBlockRows;
  const usize profile_values =
      static_cast<usize>(scoring.alphabet_size) * values;
  auto profiles = workspace.first(blocks * profile_values);
  auto previous = workspace.subspan(profiles.size(), values);
  auto current = workspace.subspan(profiles.size() + values, values);
  auto intermediate = workspace.subspan(profiles.size() + 2 * values, values);
  auto gap_state =
      workspace.subspan(profiles.size() + 3 * values, Affine ? values : 0);
  const usize state_values = profiles.size() + (Affine ? 4 : 3) * values;
  usize maximum_target = 0;
  for (const Sequence target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  auto boundary = workspace.subspan(state_values,
                                    blocks > 1 ? maximum_target + 1 : usize{0});
  auto query_gap_boundary =
      workspace.subspan(state_values + boundary.size(),
                        blocks > 1 && Affine ? maximum_target + 1 : usize{0});

  const bool restart = !has_flag(flags, AlignFlags::RequireQueryBegin) &&
                       !has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool track_best = !has_flag(flags, AlignFlags::RequireQueryEnd) &&
                          !has_flag(flags, AlignFlags::RequireTargetEnd);
  const Score origin =
      restart ? std::numeric_limits<Score>::lowest() : Score{0};
  const Score negative = std::numeric_limits<Score>::lowest();

  for (usize block = 0; block < blocks; ++block) {
    const usize query_begin = block * kScanBlockRows;
    const usize query_rows =
        std::min(kScanBlockRows, query.size() - query_begin);
    auto profile = profiles.subspan(block * profile_values, profile_values);
    for (usize target_symbol = 0; target_symbol < scoring.alphabet_size;
         ++target_symbol) {
      for (usize segment = 0; segment < segments; ++segment) {
        for (usize lane = 0; lane < lanes; ++lane) {
          const usize query_index = lane * segments + segment;
          const usize index = target_symbol * values + segment * lanes + lane;
          profile[index] =
              query_index < query_rows
                  ? static_cast<Score>(
                        scoring
                            .matrix[static_cast<usize>(
                                        query[query_begin + query_index].val) *
                                        scoring.alphabet_size +
                                    target_symbol])
                  : Score{0};
        }
      }
    }
  }

  const bool require_query_begin =
      has_flag(flags, AlignFlags::RequireQueryBegin);
  const bool require_query_end = has_flag(flags, AlignFlags::RequireQueryEnd);
  const bool require_target_begin =
      has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool require_target_end = has_flag(flags, AlignFlags::RequireTargetEnd);
  const Score scalar_open = static_cast<Score>(scoring.gap_open);
  const Score scalar_extend = static_cast<Score>(scoring.gap_extend);
  const auto boundary_score = [&](usize position, bool required) {
    if (!required || position == 0) {
      return Score{0};
    }
    if constexpr (Affine) {
      return static_cast<Score>(static_cast<i64>(scalar_open) +
                                static_cast<i64>(position - 1) * scalar_extend);
    }
    return static_cast<Score>(static_cast<i64>(position) * scalar_open);
  };
  const V encoded_zero = hn::Set(d, origin);

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const Sequence target = targets[target_index];
    if (blocks > 1) {
      for (usize target_position = 0; target_position <= target.size();
           ++target_position) {
        boundary[target_position] =
            restart ? origin
                    : boundary_score(target_position, require_target_begin);
        if constexpr (Affine) {
          const i64 gap = static_cast<i64>(boundary[target_position]) +
                          static_cast<i64>(scalar_open);
          query_gap_boundary[target_position] = static_cast<Score>(
              std::clamp<i64>(gap, std::numeric_limits<Score>::lowest(),
                              std::numeric_limits<Score>::max()));
        }
      }
    }

    V best = encoded_zero;
    Score bottom =
        restart ? origin : boundary_score(query.size(), require_query_begin);
    Score right =
        restart ? origin : boundary_score(target.size(), require_target_begin);

    for (usize block = 0; block < blocks; ++block) {
      const usize query_begin = block * kScanBlockRows;
      const usize query_rows =
          std::min(kScanBlockRows, query.size() - query_begin);
      const usize last_lane_base = (lanes - 1) * segments;
      const usize full_segments =
          query_rows > last_lane_base
              ? std::min(segments, query_rows - last_lane_base)
              : 0;
      const usize bottom_index = query_rows - 1;
      const usize bottom_segment = bottom_index % segments;
      const usize bottom_lane = bottom_index / segments;

      std::fill(previous.begin(), previous.end(), negative);
      for (usize local_query = 0; local_query < query_rows; ++local_query) {
        const usize segment = local_query % segments;
        const usize lane = local_query / segments;
        previous[segment * lanes + lane] =
            restart ? origin
                    : boundary_score(query_begin + local_query + 1,
                                     require_query_begin);
      }
      if constexpr (Affine) {
        std::fill(gap_state.begin(), gap_state.end(), negative);
      }

      Score top_left =
          blocks > 1
              ? boundary[0]
              : (restart ? origin : boundary_score(0, require_target_begin));
      for (usize target_position = 1; target_position <= target.size();
           ++target_position) {
        const Score top =
            blocks > 1
                ? boundary[target_position]
                : (restart
                       ? origin
                       : boundary_score(target_position, require_target_begin));
        const Score *const substitutions =
            profiles.data() + block * profile_values +
            static_cast<usize>(target[target_position - 1].val) * values;
        Score top_query_gap = negative;
        Score *bottom_query_gap = nullptr;
        if constexpr (Affine) {
          if (blocks > 1) {
            top_query_gap = query_gap_boundary[target_position];
            bottom_query_gap = &query_gap_boundary[target_position];
          } else {
            const i64 gap = static_cast<i64>(top) + scalar_open;
            top_query_gap = static_cast<Score>(
                std::clamp<i64>(gap, std::numeric_limits<Score>::lowest(),
                                std::numeric_limits<Score>::max()));
          }
        }
        scan_column<Score, Affine>(
            query_rows, lanes, segments, full_segments, substitutions, previous,
            current, intermediate, gap_state, scalar_open, scalar_extend,
            top_left, top, top_query_gap, bottom_query_gap, track_best, best);
        const Score block_bottom =
            previous[bottom_segment * lanes + bottom_lane];
        if (blocks > 1) {
          boundary[target_position] = block_bottom;
        }
        top_left = top;
        if (require_query_end && !require_target_end && block + 1 == blocks) {
          bottom = std::max(bottom, block_bottom);
        }
      }
      if (blocks > 1) {
        boundary[0] = restart ? origin
                              : boundary_score(query_begin + query_rows,
                                               require_query_begin);
      }

      if (!require_query_end && require_target_end) {
        for (usize local_query = 0; local_query < query_rows; ++local_query) {
          const usize segment = local_query % segments;
          const usize lane = local_query / segments;
          right = std::max(right, previous[segment * lanes + lane]);
        }
      }
    }

    Score physical;
    if (track_best) {
      physical = hn::ReduceMax(d, best);
    } else if (require_query_end && require_target_end) {
      if (blocks > 1) {
        physical = boundary[target.size()];
      } else {
        const usize bottom_index = query.size() - 1;
        physical = previous[(bottom_index % segments) * lanes +
                            bottom_index / segments];
      }
    } else if (require_query_end) {
      physical = bottom;
    } else {
      physical = right;
    }
    const i64 decoded = static_cast<i64>(physical) - static_cast<i64>(origin);
    output_scores[target_index] = static_cast<i32>(decoded);
  }
}

usize scan_i16_linear_size_target(Sequence query,
                                  std::span<const Sequence> targets,
                                  const ScoreScheme &scoring) {
  return scan_size_target<i16, Gaps::Linear>(query, targets, scoring);
}

usize scan_i16_affine_size_target(Sequence query,
                                  std::span<const Sequence> targets,
                                  const ScoreScheme &scoring) {
  return scan_size_target<i16, Gaps::Affine>(query, targets, scoring);
}

usize scan_i32_linear_size_target(Sequence query,
                                  std::span<const Sequence> targets,
                                  const ScoreScheme &scoring) {
  return scan_size_target<i32, Gaps::Linear>(query, targets, scoring);
}

usize scan_i32_affine_size_target(Sequence query,
                                  std::span<const Sequence> targets,
                                  const ScoreScheme &scoring) {
  return scan_size_target<i32, Gaps::Affine>(query, targets, scoring);
}

void scan_i16_linear_target(Sequence query, std::span<const Sequence> targets,
                            const ScoreScheme &scoring,
                            std::span<i16> workspace,
                            std::span<i32> output_scores, AlignFlags flags) {
  scan_kernel<i16, Gaps::Linear>(query, targets, scoring, workspace,
                                 output_scores, flags);
}

void scan_i16_affine_target(Sequence query, std::span<const Sequence> targets,
                            const ScoreScheme &scoring,
                            std::span<i16> workspace,
                            std::span<i32> output_scores, AlignFlags flags) {
  scan_kernel<i16, Gaps::Affine>(query, targets, scoring, workspace,
                                 output_scores, flags);
}

void scan_i32_linear_target(Sequence query, std::span<const Sequence> targets,
                            const ScoreScheme &scoring,
                            std::span<i32> workspace,
                            std::span<i32> output_scores, AlignFlags flags) {
  scan_kernel<i32, Gaps::Linear>(query, targets, scoring, workspace,
                                 output_scores, flags);
}

void scan_i32_affine_target(Sequence query, std::span<const Sequence> targets,
                            const ScoreScheme &scoring,
                            std::span<i32> workspace,
                            std::span<i32> output_scores, AlignFlags flags) {
  scan_kernel<i32, Gaps::Affine>(query, targets, scoring, workspace,
                                 output_scores, flags);
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {

HWY_EXPORT(scan_i16_linear_size_target);
HWY_EXPORT(scan_i16_affine_size_target);
HWY_EXPORT(scan_i32_linear_size_target);
HWY_EXPORT(scan_i32_affine_size_target);
HWY_EXPORT(scan_i16_linear_target);
HWY_EXPORT(scan_i16_affine_target);
HWY_EXPORT(scan_i32_linear_target);
HWY_EXPORT(scan_i32_affine_target);

template <typename Score, Gaps gaps>
usize scan_size(Sequence query, std::span<const Sequence> targets,
                const ScoreScheme &scoring) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(scan_i16_affine_size_target)(query, targets,
                                                               scoring);
    } else {
      return HWY_DYNAMIC_DISPATCH(scan_i16_linear_size_target)(query, targets,
                                                               scoring);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      return HWY_DYNAMIC_DISPATCH(scan_i32_affine_size_target)(query, targets,
                                                               scoring);
    } else {
      return HWY_DYNAMIC_DISPATCH(scan_i32_linear_size_target)(query, targets,
                                                               scoring);
    }
  }
}

template <typename Score, Gaps gaps>
void scan(Sequence query, std::span<const Sequence> targets,
          const ScoreScheme &scoring, std::span<Score> workspace,
          std::span<i32> output_scores, AlignFlags flags) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(scan_i16_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(scan_i16_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(scan_i32_affine_target)(
          query, targets, scoring, workspace, output_scores, flags);
    } else {
      HWY_DYNAMIC_DISPATCH(scan_i32_linear_target)(
          query, targets, scoring, workspace, output_scores, flags);
    }
  }
}

template usize scan_size<i16, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                            const ScoreScheme &);
template usize scan_size<i16, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                            const ScoreScheme &);
template usize scan_size<i32, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                            const ScoreScheme &);
template usize scan_size<i32, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                            const ScoreScheme &);

template void scan<i16, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                      const ScoreScheme &, std::span<i16>,
                                      std::span<i32>, AlignFlags);
template void scan<i16, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                      const ScoreScheme &, std::span<i16>,
                                      std::span<i32>, AlignFlags);
template void scan<i32, Gaps::Linear>(Sequence, std::span<const Sequence>,
                                      const ScoreScheme &, std::span<i32>,
                                      std::span<i32>, AlignFlags);
template void scan<i32, Gaps::Affine>(Sequence, std::span<const Sequence>,
                                      const ScoreScheme &, std::span<i32>,
                                      std::span<i32>, AlignFlags);

} // namespace actoralign
#endif
