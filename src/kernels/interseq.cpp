#include "kernels.h"

#include <algorithm>
#include <cassert>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/interseq.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"

#include "kernels/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

template <typename Score, bool Local, bool TrackTargetEdge>
HWY_NOINLINE void
interseq_block(Sequence query, const u8 *HWY_RESTRICT targets,
               usize lane_stride, usize target_extent, Score *HWY_RESTRICT row,
               Score *HWY_RESTRICT vertical,
               const LaneOps<Score> &HWY_RESTRICT ops,
               const u32 *HWY_RESTRICT target_lengths,
               kernels::Candidate<Score> *HWY_RESTRICT target_edges,
               typename LaneOps<Score>::V *HWY_RESTRICT best,
               typename LaneOps<Score>::V *HWY_RESTRICT best_query,
               typename LaneOps<Score>::V *HWY_RESTRICT best_target) {
  constexpr usize chains = 2;
  using UnsignedScore = std::make_unsigned_t<Score>;
  const hn::Rebind<UnsignedScore, typename LaneOps<Score>::D> du;
  const usize lanes = hn::Lanes(ops.d);

  for (usize query_position = 1; query_position <= query.size();
       ++query_position) {
    const auto query_vector =
        hn::Set(ops.d8, kernels::query_key(query[query_position - 1]));
    typename LaneOps<Score>::V northwest[chains];
    typename LaneOps<Score>::V west[chains];
    typename LaneOps<Score>::V horizontal[chains] = {ops.neg_inf, ops.neg_inf};
    const auto boundary =
        hn::Set(ops.d, ops.params.query_boundary(query_position));
    const auto query_coordinate = hn::BitCast(
        ops.d, hn::Set(du, static_cast<UnsignedScore>(query_position)));
    for (usize chain = 0; chain < chains; ++chain) {
      const usize offset = chain * lanes;
      northwest[chain] = hn::LoadU(ops.d, row + offset);
      hn::StoreU(boundary, ops.d, row + offset);
      west[chain] = boundary;
    }

    const u8 *target = targets;
    Score *cell = row + lane_stride;
    Score *vertical_cell = vertical + lane_stride;
    for (usize target_position = 0; target_position < target_extent;
         ++target_position) {
      const auto target_coordinate = hn::BitCast(
          ops.d, hn::Set(du, static_cast<UnsignedScore>(target_position + 1)));
      for (usize chain = 0; chain < chains; ++chain) {
        const usize offset = chain * lanes;
        const auto north = hn::LoadU(ops.d, cell + offset);
        const auto target_vector = hn::LoadU(ops.d8, target + offset);
        const auto diagonal = ops.add(
            northwest[chain], ops.substitution(query_vector, target_vector));
        const auto deletion =
            ops.gap(north, hn::LoadU(ops.d, vertical_cell + offset));
        horizontal[chain] = ops.gap(west[chain], horizontal[chain]);
        const auto score = ops.template clamp<Local>(
            hn::Max(diagonal, hn::Max(deletion, horizontal[chain])));
        hn::StoreU(deletion, ops.d, vertical_cell + offset);
        hn::StoreU(score, ops.d, cell + offset);

        if constexpr (Local) {
          const auto improved = hn::Gt(score, best[chain]);
          best[chain] = hn::IfThenElse(improved, score, best[chain]);
          best_query[chain] =
              hn::IfThenElse(improved, query_coordinate, best_query[chain]);
          best_target[chain] =
              hn::IfThenElse(improved, target_coordinate, best_target[chain]);
        }
        northwest[chain] = north;
        west[chain] = score;
      }
      target += lane_stride;
      cell += lane_stride;
      vertical_cell += lane_stride;
    }

    if constexpr (TrackTargetEdge) {
      for (usize lane = 0; lane < chains * lanes; ++lane) {
        const Score physical =
            row[static_cast<usize>(target_lengths[lane]) * lane_stride + lane];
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
void interseq_kernel(Sequence query, std::span<const Sequence> targets,
                     const ScoreScheme &scoring,
                     std::span<AlignmentScore> output, AlignmentMode mode,
                     Arena &arena) {
  assert(output.size() >= targets.size());
  if (targets.empty()) {
    return;
  }
  const ArenaFrame frame(arena);
  const LaneOps<Score> ops(scoring, mode);
  const bool local = mode == AlignmentMode::Local;
  const bool track_target_edge = mode == AlignmentMode::SemiGlobalTargetFixed ||
                                 mode == AlignmentMode::SemiGlobalOverlap;
  constexpr usize chains = 2;
  const usize lanes = hn::Lanes(ops.d);
  const usize physical_count =
      ((targets.size() + chains * lanes - 1) / (chains * lanes)) * chains *
      lanes;
  usize extent = 0;
  for (const Sequence target : targets) {
    extent = std::max(extent, target.size());
  }
  auto packed = arena.allocate_span<u8>(extent * physical_count);
  auto lengths = arena.allocate_span<u32>(physical_count);
  std::fill(packed.begin(), packed.end(), kernels::kTargetPadKey);
  std::fill(lengths.begin(), lengths.end(), u32{0});
  for (usize lane = 0; lane < targets.size(); ++lane) {
    lengths[lane] = static_cast<u32>(targets[lane].size());
    for (usize position = 0; position < targets[lane].size(); ++position) {
      packed[position * physical_count + lane] =
          kernels::target_key(targets[lane][position]);
    }
  }

  auto row = arena.allocate_span<Score>((extent + 1) * physical_count);
  auto vertical = arena.allocate_span<Score>((extent + 1) * physical_count);
  auto target_edges = arena.allocate_span<kernels::Candidate<Score>>(
      track_target_edge ? physical_count : 0);
  auto anywhere = arena.allocate_span<kernels::Candidate<Score>>(
      local ? physical_count : 0);
  for (usize position = 0; position <= extent; ++position) {
    const auto boundary = hn::Set(ops.d, ops.params.target_boundary(position));
    for (usize lane = 0; lane < physical_count; lane += lanes) {
      hn::StoreU(boundary, ops.d,
                 row.data() + position * physical_count + lane);
      hn::StoreU(ops.neg_inf, ops.d,
                 vertical.data() + position * physical_count + lane);
    }
  }
  if (track_target_edge) {
    for (usize lane = 0; lane < physical_count; ++lane) {
      target_edges[lane] = {
          row[static_cast<usize>(lengths[lane]) * physical_count + lane], 0,
          lengths[lane]};
    }
  }
  if (local) {
    for (usize lane = 0; lane < physical_count; ++lane) {
      anywhere[lane] = {ops.params.origin, 0, 0};
    }
  }

  using V = typename LaneOps<Score>::V;
  using UnsignedScore = std::make_unsigned_t<Score>;
  const hn::Rebind<UnsignedScore, typename LaneOps<Score>::D> du;
  for (usize first_lane = 0; first_lane < physical_count;
       first_lane += chains * lanes) {
    V best[chains];
    V best_query[chains];
    V best_target[chains];
    if (local) {
      best[0] = best[1] = hn::Set(ops.d, ops.params.origin);
      best_query[0] = best_query[1] = hn::Zero(ops.d);
      best_target[0] = best_target[1] = hn::Zero(ops.d);
    }
    if (local) {
      interseq_block<Score, true, false>(
          query, packed.data() + first_lane, physical_count, extent,
          row.data() + first_lane, vertical.data() + first_lane, ops,
          lengths.data() + first_lane, nullptr, best, best_query, best_target);
    } else if (track_target_edge) {
      interseq_block<Score, false, true>(
          query, packed.data() + first_lane, physical_count, extent,
          row.data() + first_lane, vertical.data() + first_lane, ops,
          lengths.data() + first_lane, target_edges.data() + first_lane,
          nullptr, nullptr, nullptr);
    } else {
      interseq_block<Score, false, false>(
          query, packed.data() + first_lane, physical_count, extent,
          row.data() + first_lane, vertical.data() + first_lane, ops,
          lengths.data() + first_lane, nullptr, nullptr, nullptr, nullptr);
    }

    if (local) {
      for (usize local_lane = 0; local_lane < chains * lanes; ++local_lane) {
        const usize lane = first_lane + local_lane;
        const usize chain = local_lane / lanes;
        const usize vector_lane = local_lane % lanes;
        const auto q = hn::BitCast(du, best_query[chain]);
        const auto t = hn::BitCast(du, best_target[chain]);
        anywhere[lane] = {hn::ExtractLane(best[chain], vector_lane),
                          static_cast<u32>(hn::ExtractLane(q, vector_lane)),
                          static_cast<u32>(hn::ExtractLane(t, vector_lane))};
      }
    }
  }

  for (usize lane = 0; lane < targets.size(); ++lane) {
    kernels::Candidate<Score> query_edge{row[lane],
                                         static_cast<u32>(query.size()), 0};
    if (mode == AlignmentMode::SemiGlobalQueryFixed ||
        mode == AlignmentMode::SemiGlobalOverlap) {
      for (usize position = 1; position <= lengths[lane]; ++position) {
        const kernels::Candidate<Score> candidate{
            row[position * physical_count + lane],
            static_cast<u32>(query.size()), static_cast<u32>(position)};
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
        static_cast<u32>(query.size()), lengths[lane]};
    output[lane] = kernels::finish(ops.params, anywhere_result, query_edge,
                                   target_edge, corner);
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void interseq(Sequence query, std::span<const Sequence> targets,
              const ScoreScheme &scoring, std::span<AlignmentScore> output,
              AlignmentMode mode, Arena &arena) {
  if (query.empty()) {
    scalar(query, targets, scoring, output, mode, arena);
  } else {
    static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
    HWY_EXPORT_T(InterseqDispatch, interseq_kernel<Score>);
    HWY_DYNAMIC_DISPATCH_T(InterseqDispatch)(query, targets, scoring, output,
                                             mode, arena);
  }
}

template void interseq<i16>(Sequence, std::span<const Sequence>,
                            const ScoreScheme &, std::span<AlignmentScore>,
                            AlignmentMode, Arena &);
template void interseq<i32>(Sequence, std::span<const Sequence>,
                            const ScoreScheme &, std::span<AlignmentScore>,
                            AlignmentMode, Arena &);
} // namespace actoralign
#endif
