#include "kernels/interseq.h"

#include <algorithm>
#include <cstddef>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/interseq.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

enum class KernelKind {
  Paired,
  Single,
  Tail,
};

template <typename Score, KernelKind Kind, bool Affine>
HWY_NOINLINE void interseq_block(
    const u8 *HWY_RESTRICT query, usize query_length,
    const u8 *HWY_RESTRICT targets, usize lane_stride, usize target_extent,
    const i8 *HWY_RESTRICT score_matrix, usize alphabet_size, Score gap_open,
    Score gap_extend, AlignFlags flags, Score *HWY_RESTRICT row,
    Score *HWY_RESTRICT vertical, const u32 *HWY_RESTRICT target_lengths,
    i32 *HWY_RESTRICT output_scores, usize active) {
  constexpr usize chains = Kind == KernelKind::Paired ? 2 : 1;
  constexpr bool partial = Kind == KernelKind::Tail;
  const bool require_query_begin =
      has_flag(flags, AlignFlags::RequireQueryBegin);
  const bool require_query_end = has_flag(flags, AlignFlags::RequireQueryEnd);
  const bool require_target_end = has_flag(flags, AlignFlags::RequireTargetEnd);
  const bool restart =
      !require_query_begin && !has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool track_best = !require_query_end && !require_target_end;
  const bool target_end = !require_query_end && require_target_end;

  // If alphabet is small (which is true for DNA), we can optimise to just a single table lookup
  const bool two_tables = alphabet_size > 16;

  using D = hn::ScalableTag<Score>;
  const D d;
  const hn::Rebind<u8, decltype(d)> du8;
  const hn::Rebind<i8, decltype(d)> di8;
  using V = hn::Vec<decltype(d)>;
#if HWY_TARGET != HWY_SCALAR
  const hn::ScalableTag<i8> dtable;
#endif

  const usize lanes = hn::Lanes(d);
  const auto open = hn::Set(d, gap_open);
  const auto extend = hn::Set(d, gap_extend);
  const auto negative = hn::Set(d, std::numeric_limits<Score>::lowest());
  const Score origin =
      restart ? std::numeric_limits<Score>::lowest() : Score{0};
  const auto encoded_zero = hn::Set(d, origin);
  const auto boundary_score = [&](usize position, bool required) {
    if (!required || position == 0) {
      return Score{0};
    }
    if constexpr (Affine) {
      return static_cast<Score>(static_cast<i64>(gap_open) +
                                static_cast<i64>(position - 1) * gap_extend);
    }
    return static_cast<Score>(static_cast<i64>(position) * gap_open);
  };
#if HWY_TARGET != HWY_SCALAR
  const auto table_offset = hn::Set(du8, u8{16});
  const auto table_boundary = hn::Set(du8, u8{15});
#endif

  V target_length[chains];
  if (track_best) {
    for (usize chain = 0; chain < chains; ++chain) {
      alignas(64) Score values[HWY_MAX_LANES_D(D)]{};
      const usize chain_lane = chain * lanes;
      const usize chain_active =
          partial ? active : std::min(lanes, chains * lanes - chain_lane);
      for (usize lane = 0; lane < chain_active; ++lane) {
        values[lane] = static_cast<Score>(target_lengths[chain_lane + lane]);
      }
      target_length[chain] = hn::LoadU(d, values);
    }
  }

  V best[chains];
  for (usize chain = 0; chain < chains; ++chain) {
    best[chain] = encoded_zero;
  }

  for (usize query_position = 1; query_position <= query_length;
       ++query_position) {
    const i8 *const score_row =
        score_matrix +
        static_cast<usize>(query[query_position - 1]) * alphabet_size;
#if HWY_TARGET != HWY_SCALAR
    const auto score_table_low = [&] {
      if (two_tables) {
        return hn::LoadDup128(dtable, score_row);
      }
      return hn::BroadcastBlock<0>(hn::LoadN(dtable, score_row, alphabet_size));
    }();
    const auto score_table_high = [&] {
      if (two_tables) {
        return hn::BroadcastBlock<0>(
            hn::LoadN(dtable, score_row + 16, alphabet_size - 16));
      }
      return hn::Zero(dtable);
    }();
#endif

    V northwest[chains];
    V west[chains];
    V horizontal[chains];
    const auto boundary = hn::Set(
        d,
        restart ? origin : boundary_score(query_position, require_query_begin));

    if constexpr (Affine) {
      horizontal[0] = negative;
      if constexpr (chains == 2) {
        horizontal[1] = negative;
      }
    }

    HWY_UNROLL(2)
    for (usize chain = 0; chain < chains; ++chain) {
      const usize chain_lane = chain * lanes;
      if constexpr (partial) {
        northwest[chain] = hn::LoadN(d, row + chain_lane, active);
        hn::StoreN(boundary, d, row + chain_lane, active);
      } else {
        northwest[chain] = hn::LoadU(d, row + chain_lane);
        hn::StoreU(boundary, d, row + chain_lane);
      }
      west[chain] = boundary;
    }

    const u8 *target = targets;
    Score *cell = row + lane_stride;
    Score *vertical_cell = vertical;
    if constexpr (Affine) {
      vertical_cell += lane_stride;
    }
    for (usize target_position = 0; target_position < target_extent;
         ++target_position) {
      HWY_UNROLL(2)
      for (usize chain = 0; chain < chains; ++chain) {
        const usize chain_lane = chain * lanes;
        const auto north = [&] {
          if constexpr (partial) {
            return hn::LoadN(d, cell + chain_lane, active);
          } else {
            return hn::LoadU(d, cell + chain_lane);
          }
        }();

#if HWY_TARGET == HWY_SCALAR
        const auto substitution =
            hn::Set(d, static_cast<Score>(score_row[target[chain_lane]]));
#else
        const auto symbols = [&] {
          if constexpr (partial) {
            return hn::LoadN(du8, target + chain_lane, active);
          } else {
            return hn::LoadU(du8, target + chain_lane);
          }
        }();
        const auto score_bytes = [&] {
          const auto low = hn::TableLookupBytes(score_table_low, symbols);
          if (!two_tables) {
            return hn::BitCast(di8, low);
          } else {
            const auto high = hn::TableLookupBytes(
                score_table_high, hn::Sub(symbols, table_offset));
            return hn::BitCast(
                di8,
                hn::IfThenElse(hn::Gt(symbols, table_boundary), high, low));
          }
        }();
        const auto substitution = hn::PromoteTo(d, score_bytes);
#endif

        const auto diagonal = hn::SaturatedAdd(northwest[chain], substitution);
        V score;
        if constexpr (Affine) {
          const auto old_vertical = [&] {
            if constexpr (partial) {
              return hn::LoadN(d, vertical_cell + chain_lane, active);
            } else {
              return hn::LoadU(d, vertical_cell + chain_lane);
            }
          }();
          const auto vertical_gap =
              hn::Max(hn::SaturatedAdd(north, open),
                      hn::SaturatedAdd(old_vertical, extend));
          horizontal[chain] =
              hn::Max(hn::SaturatedAdd(west[chain], open),
                      hn::SaturatedAdd(horizontal[chain], extend));
          score = hn::Max(diagonal, hn::Max(vertical_gap, horizontal[chain]));

          if constexpr (partial) {
            hn::StoreN(vertical_gap, d, vertical_cell + chain_lane, active);
          } else {
            hn::StoreU(vertical_gap, d, vertical_cell + chain_lane);
          }
        } else {
          const auto insertion = hn::SaturatedAdd(north, open);
          const auto deletion = hn::SaturatedAdd(west[chain], open);
          score = hn::Max(diagonal, hn::Max(insertion, deletion));
        }

        if (track_best) {
          const auto valid =
              hn::Lt(hn::Set(d, static_cast<Score>(target_position)),
                     target_length[chain]);
          best[chain] =
              hn::Max(best[chain], hn::IfThenElse(valid, score, encoded_zero));
        }

        if constexpr (partial) {
          hn::StoreN(score, d, cell + chain_lane, active);
        } else {
          hn::StoreU(score, d, cell + chain_lane);
        }
        northwest[chain] = north;
        west[chain] = score;
      }

      target += lane_stride;
      cell += lane_stride;
      if constexpr (Affine) {
        vertical_cell += lane_stride;
      }
    }

    if (target_end) {
      const usize block_lanes = partial ? active : chains * lanes;
      for (usize lane = 0; lane < block_lanes; ++lane) {
        const Score physical =
            row[static_cast<usize>(target_lengths[lane]) * lane_stride + lane];
        const i32 decoded = static_cast<i32>(static_cast<i64>(physical) -
                                             static_cast<i64>(origin));
        output_scores[lane] = std::max(output_scores[lane], decoded);
      }
    }
  }

  if (track_best) {
    const usize block_lanes = partial ? active : chains * lanes;
    for (usize chain = 0; chain < chains; ++chain) {
      const usize chain_lane = chain * lanes;
      for (usize lane = 0; lane < lanes && chain_lane + lane < block_lanes;
           ++lane) {
        const Score physical = hn::ExtractLane(best[chain], lane);
        const i32 decoded = static_cast<i32>(static_cast<i64>(physical) -
                                             static_cast<i64>(origin));
        output_scores[chain_lane + lane] =
            std::max(output_scores[chain_lane + lane], decoded);
      }
    }
  }
}

template <typename Score, Gaps gaps>
void interseq_kernel(Sequence query, std::span<const Base> targets,
                     std::span<const u32> target_lengths,
                     const ScoreScheme &scoring, std::span<Score> workspace,
                     std::span<i32> output_scores, AlignFlags flags) {
  constexpr bool Affine = gaps == Gaps::Affine;
  const hn::ScalableTag<Score> d;
  const usize lanes = hn::Lanes(d);
  const usize target_count = target_lengths.size();
  const usize lane_stride = target_count;
  const usize target_extent = targets.size() / lane_stride;
  const bool require_query_end = has_flag(flags, AlignFlags::RequireQueryEnd);
  const bool require_target_begin =
      has_flag(flags, AlignFlags::RequireTargetBegin);
  const bool require_target_end = has_flag(flags, AlignFlags::RequireTargetEnd);
  const bool restart =
      !has_flag(flags, AlignFlags::RequireQueryBegin) && !require_target_begin;
  const i8 *const score_matrix = scoring.matrix.data();
  const usize alphabet_size = scoring.alphabet_size;
  const Score gap_open = static_cast<Score>(scoring.gap_open);
  const Score gap_extend = static_cast<Score>(scoring.gap_extend);
  const Score origin =
      restart ? std::numeric_limits<Score>::lowest() : Score{0};
  const auto boundary_score = [&](usize position, bool required) {
    if (!required || position == 0) {
      return Score{0};
    }
    if constexpr (Affine) {
      return static_cast<Score>(static_cast<i64>(gap_open) +
                                static_cast<i64>(position - 1) * gap_extend);
    }
    return static_cast<Score>(static_cast<i64>(position) * gap_open);
  };
  Score *const row = workspace.data();
  Score *vertical = nullptr;
  if constexpr (Affine) {
    vertical = row + (target_extent + 1) * lane_stride;
  }

  Score *boundary_row = row;
  Score *vertical_row = vertical;
  const auto negative = hn::Set(d, std::numeric_limits<Score>::lowest());
  for (usize target = 0; target <= target_extent; ++target) {
    const auto boundary = hn::Set(
        d, restart ? origin : boundary_score(target, require_target_begin));

    usize lane = 0;
    for (; lane + lanes <= target_count; lane += lanes) {
      hn::StoreU(boundary, d, boundary_row + lane);
      if constexpr (Affine) {
        hn::StoreU(negative, d, vertical_row + lane);
      }
    }
    if (lane < target_count) {
      hn::StoreN(boundary, d, boundary_row + lane, target_count - lane);
      if constexpr (Affine) {
        hn::StoreN(negative, d, vertical_row + lane, target_count - lane);
      }
    }
    boundary_row += lane_stride;
    if constexpr (Affine) {
      vertical_row += lane_stride;
    }
  }

  std::fill(output_scores.begin(), output_scores.end(), 0);
  if (!require_query_end && require_target_end) {
    for (usize output_lane = 0; output_lane < target_count; ++output_lane) {
      const Score physical =
          row[static_cast<usize>(target_lengths[output_lane]) * lane_stride +
              output_lane];
      output_scores[output_lane] = static_cast<i32>(static_cast<i64>(physical) -
                                                    static_cast<i64>(origin));
    }
  }

  usize lane = 0;
  const usize pair_width = 2 * lanes;
  for (; lane + pair_width <= target_count; lane += pair_width) {
    interseq_block<Score, KernelKind::Paired, Affine>(
        reinterpret_cast<const u8 *>(query.data()), query.size(),
        reinterpret_cast<const u8 *>(targets.data()) + lane, lane_stride,
        target_extent, score_matrix, alphabet_size, gap_open, gap_extend, flags,
        row + lane, Affine ? vertical + lane : nullptr,
        target_lengths.data() + lane, output_scores.data() + lane, lanes);
  }
  if (lane + lanes <= target_count) {
    interseq_block<Score, KernelKind::Single, Affine>(
        reinterpret_cast<const u8 *>(query.data()), query.size(),
        reinterpret_cast<const u8 *>(targets.data()) + lane, lane_stride,
        target_extent, score_matrix, alphabet_size, gap_open, gap_extend, flags,
        row + lane, Affine ? vertical + lane : nullptr,
        target_lengths.data() + lane, output_scores.data() + lane, lanes);
    lane += lanes;
  }
  if (lane < target_count) {
    interseq_block<Score, KernelKind::Tail, Affine>(
        reinterpret_cast<const u8 *>(query.data()), query.size(),
        reinterpret_cast<const u8 *>(targets.data()) + lane, lane_stride,
        target_extent, score_matrix, alphabet_size, gap_open, gap_extend, flags,
        row + lane, Affine ? vertical + lane : nullptr,
        target_lengths.data() + lane, output_scores.data() + lane,
        target_count - lane);
  }

  if (require_query_end) {
    for (usize output_lane = 0; output_lane < target_count; ++output_lane) {
      if (require_target_end) {
        const Score physical =
            row[static_cast<usize>(target_lengths[output_lane]) * lane_stride +
                output_lane];
        output_scores[output_lane] = static_cast<i32>(
            static_cast<i64>(physical) - static_cast<i64>(origin));
        continue;
      }

      Score best = std::numeric_limits<Score>::lowest();
      for (usize target = 0; target <= target_lengths[output_lane]; ++target) {
        best = std::max(best, row[target * lane_stride + output_lane]);
      }
      output_scores[output_lane] =
          static_cast<i32>(static_cast<i64>(best) - static_cast<i64>(origin));
    }
  }
}

void interseq_i16_linear_target(Sequence query, std::span<const Base> targets,
                                std::span<const u32> target_lengths,
                                const ScoreScheme &scoring,
                                std::span<i16> workspace,
                                std::span<i32> output_scores,
                                AlignFlags flags) {
  interseq_kernel<i16, Gaps::Linear>(query, targets, target_lengths, scoring,
                                     workspace, output_scores, flags);
}

void interseq_i16_affine_target(Sequence query, std::span<const Base> targets,
                                std::span<const u32> target_lengths,
                                const ScoreScheme &scoring,
                                std::span<i16> workspace,
                                std::span<i32> output_scores,
                                AlignFlags flags) {
  interseq_kernel<i16, Gaps::Affine>(query, targets, target_lengths, scoring,
                                     workspace, output_scores, flags);
}

void interseq_i32_linear_target(Sequence query, std::span<const Base> targets,
                                std::span<const u32> target_lengths,
                                const ScoreScheme &scoring,
                                std::span<i32> workspace,
                                std::span<i32> output_scores,
                                AlignFlags flags) {
  interseq_kernel<i32, Gaps::Linear>(query, targets, target_lengths, scoring,
                                     workspace, output_scores, flags);
}

void interseq_i32_affine_target(Sequence query, std::span<const Base> targets,
                                std::span<const u32> target_lengths,
                                const ScoreScheme &scoring,
                                std::span<i32> workspace,
                                std::span<i32> output_scores,
                                AlignFlags flags) {
  interseq_kernel<i32, Gaps::Affine>(query, targets, target_lengths, scoring,
                                     workspace, output_scores, flags);
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {

HWY_EXPORT(interseq_i16_linear_target);
HWY_EXPORT(interseq_i16_affine_target);
HWY_EXPORT(interseq_i32_linear_target);
HWY_EXPORT(interseq_i32_affine_target);

template <typename Score, Gaps gaps>
usize interseq_size(std::span<const Base> targets,
                    std::span<const u32> target_lengths) noexcept {
  static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
  const usize target_extent = targets.size() / target_lengths.size();
  const usize rows = gaps == Gaps::Affine ? 2 : 1;
  return rows * (target_extent + 1) * target_lengths.size();
}

template <typename Score, Gaps gaps>
void interseq(Sequence query, std::span<const Base> targets,
              std::span<const u32> target_lengths, const ScoreScheme &scoring,
              std::span<Score> workspace, std::span<i32> output_scores,
              AlignFlags flags) {
  if constexpr (std::is_same_v<Score, i16>) {
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(interseq_i16_affine_target)(
          query, targets, target_lengths, scoring, workspace, output_scores,
          flags);
    } else {
      HWY_DYNAMIC_DISPATCH(interseq_i16_linear_target)(
          query, targets, target_lengths, scoring, workspace, output_scores,
          flags);
    }
  } else {
    static_assert(std::is_same_v<Score, i32>);
    if constexpr (gaps == Gaps::Affine) {
      HWY_DYNAMIC_DISPATCH(interseq_i32_affine_target)(
          query, targets, target_lengths, scoring, workspace, output_scores,
          flags);
    } else {
      HWY_DYNAMIC_DISPATCH(interseq_i32_linear_target)(
          query, targets, target_lengths, scoring, workspace, output_scores,
          flags);
    }
  }
}

template usize interseq_size<i16, Gaps::Linear>(std::span<const Base>,
                                                std::span<const u32>) noexcept;
template usize interseq_size<i16, Gaps::Affine>(std::span<const Base>,
                                                std::span<const u32>) noexcept;
template usize interseq_size<i32, Gaps::Linear>(std::span<const Base>,
                                                std::span<const u32>) noexcept;
template usize interseq_size<i32, Gaps::Affine>(std::span<const Base>,
                                                std::span<const u32>) noexcept;

template void interseq<i16, Gaps::Linear>(Sequence, std::span<const Base>,
                                          std::span<const u32>,
                                          const ScoreScheme &, std::span<i16>,
                                          std::span<i32>, AlignFlags);
template void interseq<i16, Gaps::Affine>(Sequence, std::span<const Base>,
                                          std::span<const u32>,
                                          const ScoreScheme &, std::span<i16>,
                                          std::span<i32>, AlignFlags);
template void interseq<i32, Gaps::Linear>(Sequence, std::span<const Base>,
                                          std::span<const u32>,
                                          const ScoreScheme &, std::span<i32>,
                                          std::span<i32>, AlignFlags);
template void interseq<i32, Gaps::Affine>(Sequence, std::span<const Base>,
                                          std::span<const u32>,
                                          const ScoreScheme &, std::span<i32>,
                                          std::span<i32>, AlignFlags);

} // namespace actoralign
#endif
