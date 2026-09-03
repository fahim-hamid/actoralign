#include <algorithm>
#include <limits>
#include <type_traits>

#include "align/internal.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/kernels/interseq.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

template <typename Score>
HWY_INLINE void merge_block_best(const LaneOps<Score> &ops,
                                 const typename LaneOps<Score>::V *HWY_RESTRICT block_score,
                                 const typename LaneOps<Score>::V *HWY_RESTRICT block_target,
                                 usize query_position,
                                 usize target_begin,
                                 kernels::Candidate<Score> *HWY_RESTRICT anywhere) noexcept {
  constexpr usize chains = 2;
  using D = typename LaneOps<Score>::D;
  using DU = typename LaneOps<Score>::DU;
  using U = typename LaneOps<Score>::U;
  constexpr usize max_lanes = D{}.MaxLanes();
  const DU du;
  HWY_ALIGN std::array<Score, chains * max_lanes> scores;
  HWY_ALIGN std::array<U, chains * max_lanes> targets;
  const usize lanes = hn::Lanes(ops.d);

  for (usize chain = 0; chain < chains; ++chain) {
    hn::StoreU(block_score[chain], ops.d, scores.data() + chain * max_lanes);
    hn::StoreU(hn::BitCast(du, block_target[chain]), du, targets.data() + chain * max_lanes);
  }
  for (usize chain = 0; chain < chains; ++chain) {
    for (usize lane = 0; lane < lanes; ++lane) {
      const usize index = chain * lanes + lane;
      const usize stored = chain * max_lanes + lane;
      const kernels::Candidate<Score> candidate{
          scores[stored],
          static_cast<u32>(query_position),
          static_cast<u32>(target_begin + static_cast<usize>(targets[stored]))};
      if (kernels::better(candidate, anywhere[index])) {
        anywhere[index] = candidate;
      }
    }
  }
}

template <typename Score>
HWY_NOINLINE void merge_row_best([[maybe_unused]] const LaneOps<Score> &ops,
                                 typename LaneOps<Score>::V query_coordinate,
                                 const typename LaneOps<Score>::V *HWY_RESTRICT row_score,
                                 const typename LaneOps<Score>::V *HWY_RESTRICT row_target,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_score,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_query,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_target) noexcept {
  constexpr usize chains = 2;
  for (usize chain = 0; chain < chains; ++chain) {
    const auto improved = hn::Gt(row_score[chain], best_score[chain]);
    best_score[chain] = hn::IfThenElse(improved, row_score[chain], best_score[chain]);
    best_query[chain] = hn::IfThenElse(improved, query_coordinate, best_query[chain]);
    best_target[chain] = hn::IfThenElse(improved, row_target[chain], best_target[chain]);
  }
}

template <typename Score>
[[nodiscard]] HWY_INLINE typename LaneOps<Score>::V interseq_cell(
    const LaneOps<Score> &HWY_RESTRICT ops,
    typename LaneOps<Score>::Profile substitution_profile,
    bool linear_gap,
    const u8 *HWY_RESTRICT target,
    Score *HWY_RESTRICT cell,
    Score *HWY_RESTRICT vertical_cell,
    usize offset,
    typename LaneOps<Score>::V &HWY_RESTRICT northwest,
    typename LaneOps<Score>::V &HWY_RESTRICT west,
    typename LaneOps<Score>::V &HWY_RESTRICT horizontal) noexcept {
  const auto north = hn::LoadU(ops.d, cell + offset);
  const auto target_vector = hn::LoadU(ops.d8, target + offset);
  const auto diagonal =
      ops.add(northwest, ops.profile_substitution(target_vector, substitution_profile));
  typename LaneOps<Score>::V gap;
  if (linear_gap) {
    gap = ops.add(hn::Max(north, west), ops.open);
  } else {
    const auto deletion = ops.gap(north, hn::LoadU(ops.d, vertical_cell + offset));
    horizontal = ops.gap(west, horizontal);
    hn::StoreU(deletion, ops.d, vertical_cell + offset);
    gap = hn::Max(deletion, horizontal);
  }
  const auto score = ops.restart(hn::Max(diagonal, gap));
  hn::StoreU(score, ops.d, cell + offset);
  northwest = north;
  west = score;
  return score;
}

template <typename Score>
HWY_INLINE void retain_target(typename LaneOps<Score>::V score,
                              typename LaneOps<Score>::V coordinate,
                              typename LaneOps<Score>::V &best_score,
                              typename LaneOps<Score>::V &best_target) noexcept {
  const auto improved = hn::Gt(score, best_score);
  best_score = hn::IfThenElse(improved, score, best_score);
  best_target = hn::IfThenElse(improved, coordinate, best_target);
}

template <bool LinearGap>
HWY_NOINLINE void interseq_block_wide(SequenceView query,
                                      const u8 *HWY_RESTRICT targets,
                                      usize lane_stride,
                                      usize target_extent,
                                      i16 *HWY_RESTRICT row,
                                      i16 *HWY_RESTRICT vertical,
                                      const LaneOps<i16> &HWY_RESTRICT ops,
                                      kernels::Candidate<i16> *HWY_RESTRICT anywhere) {
  constexpr usize chains = 2;
  using DU = LaneOps<i16>::DU;
  using U = LaneOps<i16>::U;
  const DU du;
  const usize lanes = hn::Lanes(ops.d);
  const auto profiles = kernels::make_profiles(ops.params);
  constexpr usize coordinate_extent = std::numeric_limits<U>::max();

  for (usize query_position = 1; query_position <= query.size(); ++query_position) {
    const auto substitution_profile = ops.profile(profiles.data(), query[query_position - 1]);
    LaneOps<i16>::V northwest[chains];
    LaneOps<i16>::V west[chains];
    LaneOps<i16>::V horizontal[chains];
    const auto boundary = hn::Set(ops.d, ops.params.query_boundary(query_position));
    for (usize chain = 0; chain < chains; ++chain) {
      const usize offset = chain * lanes;
      horizontal[chain] = ops.neg_inf;
      northwest[chain] = hn::LoadU(ops.d, row + offset);
      hn::StoreU(boundary, ops.d, row + offset);
      west[chain] = boundary;
    }

    const u8 *target = targets;
    i16 *cell = row + lane_stride;
    i16 *vertical_cell = LinearGap ? nullptr : vertical + lane_stride;
    usize target_position = 0;
    while (target_position < target_extent) {
      const usize target_begin = target_position;
      const usize target_end =
          target_begin + std::min(target_extent - target_begin, coordinate_extent);
      LaneOps<i16>::V block_score[chains];
      LaneOps<i16>::V block_target[chains];
      for (usize chain = 0; chain < chains; ++chain) {
        block_score[chain] = ops.neg_inf;
        block_target[chain] = hn::Zero(ops.d);
      }

      for (; target_position < target_end; ++target_position) {
        const auto target_coordinate =
            hn::BitCast(ops.d, hn::Set(du, static_cast<U>(target_position - target_begin + 1)));
        for (usize chain = 0; chain < chains; ++chain) {
          const usize offset = chain * lanes;
          const auto score = interseq_cell(ops,
                                           substitution_profile,
                                           LinearGap,
                                           target,
                                           cell,
                                           vertical_cell,
                                           offset,
                                           northwest[chain],
                                           west[chain],
                                           horizontal[chain]);
          retain_target<i16>(score, target_coordinate, block_score[chain], block_target[chain]);
        }
        target += lane_stride;
        cell += lane_stride;
        if constexpr (!LinearGap) {
          vertical_cell += lane_stride;
        }
      }
      merge_block_best(ops, block_score, block_target, query_position, target_begin, anywhere);
    }
  }
}

template <typename Score, bool TrackTargetEdge>
HWY_NOINLINE void interseq_block(SequenceView query,
                                 const u8 *HWY_RESTRICT targets,
                                 usize lane_stride,
                                 usize target_extent,
                                 Score *HWY_RESTRICT row,
                                 Score *HWY_RESTRICT vertical,
                                 const LaneOps<Score> &HWY_RESTRICT ops,
                                 const u32 *HWY_RESTRICT target_lengths,
                                 kernels::Candidate<Score> *HWY_RESTRICT target_edges,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_score,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_query,
                                 typename LaneOps<Score>::V *HWY_RESTRICT best_target) {
  constexpr usize chains = 2;
  using U = typename LaneOps<Score>::U;
  const typename LaneOps<Score>::DU du;
  const usize lanes = hn::Lanes(ops.d);
  const auto profiles = kernels::make_profiles(ops.params);

  for (usize query_position = 1; query_position <= query.size(); ++query_position) {
    const auto substitution_profile = ops.profile(profiles.data(), query[query_position - 1]);
    typename LaneOps<Score>::V northwest[chains];
    typename LaneOps<Score>::V west[chains];
    typename LaneOps<Score>::V horizontal[chains];
    typename LaneOps<Score>::V row_score[chains];
    typename LaneOps<Score>::V row_target[chains];
    const auto boundary = hn::Set(ops.d, ops.params.query_boundary(query_position));
    const auto query_coordinate = hn::BitCast(ops.d, hn::Set(du, static_cast<U>(query_position)));
    for (usize chain = 0; chain < chains; ++chain) {
      const usize offset = chain * lanes;
      horizontal[chain] = ops.neg_inf;
      row_score[chain] = ops.neg_inf;
      row_target[chain] = hn::Zero(ops.d);
      northwest[chain] = hn::LoadU(ops.d, row + offset);
      hn::StoreU(boundary, ops.d, row + offset);
      west[chain] = boundary;
    }

    const u8 *target = targets;
    Score *cell = row + lane_stride;
    Score *vertical_cell = ops.linear_gap ? nullptr : vertical + lane_stride;
    for (usize target_position = 0; target_position < target_extent; ++target_position) {
      const auto target_coordinate =
          hn::BitCast(ops.d, hn::Set(du, static_cast<U>(target_position + 1)));
      for (usize chain = 0; chain < chains; ++chain) {
        const usize offset = chain * lanes;
        const auto score = interseq_cell(ops,
                                         substitution_profile,
                                         ops.linear_gap,
                                         target,
                                         cell,
                                         vertical_cell,
                                         offset,
                                         northwest[chain],
                                         west[chain],
                                         horizontal[chain]);
        retain_target<Score>(score, target_coordinate, row_score[chain], row_target[chain]);
      }
      target += lane_stride;
      cell += lane_stride;
      if (!ops.linear_gap) {
        vertical_cell += lane_stride;
      }
    }

    merge_row_best(
        ops, query_coordinate, row_score, row_target, best_score, best_query, best_target);

    if constexpr (TrackTargetEdge) {
      for (usize lane = 0; lane < chains * lanes; ++lane) {
        const Score physical = row[static_cast<usize>(target_lengths[lane]) * lane_stride + lane];
        const kernels::Candidate<Score> candidate{
            physical, static_cast<u32>(query_position), target_lengths[lane]};
        if (kernels::better(candidate, target_edges[lane])) {
          target_edges[lane] = candidate;
        }
      }
    }
  }
}

template <typename Score>
void interseq_kernel(SequenceView query,
                     std::span<const SequenceView> targets,
                     const ScoreScheme &scoring,
                     std::span<AlignmentScore> output,
                     AlignmentMode mode,
                     Arena &arena) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  if (targets.empty()) {
    return;
  }
  const ArenaFrame frame(arena);
  const LaneOps<Score> ops(scoring, mode);
  const bool local = mode == AlignmentMode::Local;
  const bool track_target_edge =
      mode == AlignmentMode::SemiGlobalTargetFixed || mode == AlignmentMode::SemiGlobalOverlap;
  constexpr usize chains = 2;
  const usize lanes = hn::Lanes(ops.d);
  const usize physical_count =
      ((targets.size() + chains * lanes - 1) / (chains * lanes)) * chains * lanes;
  usize extent = 0;
  for (const SequenceView target : targets) {
    extent = std::max(extent, target.size());
  }
  auto packed = arena.allocate_span<u8>(extent * physical_count);
  auto lengths = arena.allocate_span<u32>(physical_count);
  std::fill(packed.begin(), packed.end(), kernels::kProfilePadKey);
  std::fill(lengths.begin(), lengths.end(), u32{0});
  for (usize lane = 0; lane < targets.size(); ++lane) {
    lengths[lane] = static_cast<u32>(targets[lane].size());
    for (usize position = 0; position < targets[lane].size(); ++position) {
      packed[position * physical_count + lane] = kernels::target_key(targets[lane][position]);
    }
  }

  auto row = arena.allocate_span<Score>((extent + 1) * physical_count);
  auto vertical = arena.allocate_span<Score>(ops.linear_gap ? 0 : (extent + 1) * physical_count);
  auto target_edges =
      arena.allocate_span<kernels::Candidate<Score>>(track_target_edge ? physical_count : 0);
  auto anywhere = arena.allocate_span<kernels::Candidate<Score>>(local ? physical_count : 0);
  for (usize position = 0; position <= extent; ++position) {
    const auto boundary = hn::Set(ops.d, ops.params.target_boundary(position));
    for (usize lane = 0; lane < physical_count; lane += lanes) {
      hn::StoreU(boundary, ops.d, row.data() + position * physical_count + lane);
      if (!ops.linear_gap) {
        hn::StoreU(ops.neg_inf, ops.d, vertical.data() + position * physical_count + lane);
      }
    }
  }
  if (track_target_edge) {
    for (usize lane = 0; lane < physical_count; ++lane) {
      target_edges[lane] = {
          row[static_cast<usize>(lengths[lane]) * physical_count + lane], 0, lengths[lane]};
    }
  }
  if (local) {
    for (usize lane = 0; lane < physical_count; ++lane) {
      anywhere[lane] = {ops.params.origin, 0, 0};
    }
  }

  const bool wide_coordinates =
      local && std::is_same_v<Score, i16> &&
      (query.size() > std::numeric_limits<u16>::max() || extent > std::numeric_limits<u16>::max());
  using V = typename LaneOps<Score>::V;
  using DU = typename LaneOps<Score>::DU;
  const DU du;
  for (usize first_lane = 0; first_lane < physical_count; first_lane += chains * lanes) {
    V best_score[chains];
    V best_query[chains];
    V best_target[chains];
    for (usize chain = 0; chain < chains; ++chain) {
      best_score[chain] = hn::Set(ops.d, ops.params.origin);
      best_query[chain] = hn::Zero(ops.d);
      best_target[chain] = hn::Zero(ops.d);
    }
    Score *vertical_block = ops.linear_gap ? nullptr : vertical.data() + first_lane;
    kernels::Candidate<Score> *anywhere_block = local ? anywhere.data() + first_lane : nullptr;
    if constexpr (std::is_same_v<Score, i16>) {
      if (wide_coordinates) {
        if (ops.linear_gap) {
          interseq_block_wide<true>(query,
                                    packed.data() + first_lane,
                                    physical_count,
                                    extent,
                                    row.data() + first_lane,
                                    vertical_block,
                                    ops,
                                    anywhere_block);
        } else {
          interseq_block_wide<false>(query,
                                     packed.data() + first_lane,
                                     physical_count,
                                     extent,
                                     row.data() + first_lane,
                                     vertical_block,
                                     ops,
                                     anywhere_block);
        }
        continue;
      }
    }
    if (track_target_edge) {
      interseq_block<Score, true>(query,
                                  packed.data() + first_lane,
                                  physical_count,
                                  extent,
                                  row.data() + first_lane,
                                  vertical_block,
                                  ops,
                                  lengths.data() + first_lane,
                                  target_edges.data() + first_lane,
                                  best_score,
                                  best_query,
                                  best_target);
    } else {
      interseq_block<Score, false>(query,
                                   packed.data() + first_lane,
                                   physical_count,
                                   extent,
                                   row.data() + first_lane,
                                   vertical_block,
                                   ops,
                                   lengths.data() + first_lane,
                                   nullptr,
                                   best_score,
                                   best_query,
                                   best_target);
    }

    if (local && !wide_coordinates) {
      for (usize local_lane = 0; local_lane < chains * lanes; ++local_lane) {
        const usize lane = first_lane + local_lane;
        const usize chain = local_lane / lanes;
        const usize vector_lane = local_lane % lanes;
        const auto q = hn::BitCast(du, best_query[chain]);
        const auto t = hn::BitCast(du, best_target[chain]);
        anywhere[lane] = {hn::ExtractLane(best_score[chain], vector_lane),
                          static_cast<u32>(hn::ExtractLane(q, vector_lane)),
                          static_cast<u32>(hn::ExtractLane(t, vector_lane))};
      }
    }
  }

  for (usize lane = 0; lane < targets.size(); ++lane) {
    kernels::Candidate<Score> query_edge{row[lane], static_cast<u32>(query.size()), 0};
    if (mode == AlignmentMode::SemiGlobalQueryFixed || mode == AlignmentMode::SemiGlobalOverlap) {
      for (usize position = 1; position <= lengths[lane]; ++position) {
        const kernels::Candidate<Score> candidate{row[position * physical_count + lane],
                                                  static_cast<u32>(query.size()),
                                                  static_cast<u32>(position)};
        if (kernels::better(candidate, query_edge)) {
          query_edge = candidate;
        }
      }
    }
    kernels::Candidate<Score> anywhere_result{ops.params.origin, 0, 0};
    if (local) {
      anywhere_result = anywhere[lane];
    }
    kernels::Candidate<Score> target_edge{
        ops.params.target_boundary(lengths[lane]), 0, lengths[lane]};
    if (track_target_edge) {
      target_edge = target_edges[lane];
    }
    const kernels::Candidate<Score> corner{
        row[static_cast<usize>(lengths[lane]) * physical_count + lane],
        static_cast<u32>(query.size()),
        lengths[lane]};
    output[lane] = kernels::finish(ops.params, anywhere_result, query_edge, target_edge, corner);
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void interseq_width(SequenceView query,
                    std::span<const SequenceView> targets,
                    const ScoreScheme &scoring,
                    AlignmentMode mode,
                    Arena &arena,
                    std::span<AlignmentScore> output) {
  if (query.empty()) {
    scalar(query, targets, scoring, mode, arena, output);
  } else {
    static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
    HWY_EXPORT_T(InterseqDispatch, interseq_kernel<Score>);
    HWY_DYNAMIC_DISPATCH_T(InterseqDispatch)(query, targets, scoring, output, mode, arena);
  }
}

void interseq_i16(SequenceView query,
                  std::span<const SequenceView> targets,
                  const ScoreScheme &scoring,
                  AlignmentMode mode,
                  Arena &arena,
                  std::span<AlignmentScore> output) {
  interseq_width<i16>(query, targets, scoring, mode, arena, output);
}

void interseq_i32(SequenceView query,
                  std::span<const SequenceView> targets,
                  const ScoreScheme &scoring,
                  AlignmentMode mode,
                  Arena &arena,
                  std::span<AlignmentScore> output) {
  interseq_width<i32>(query, targets, scoring, mode, arena, output);
}
} // namespace actoralign
#endif
