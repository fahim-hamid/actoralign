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

template <typename Score, bool LinearGap, bool WideCoordinates, bool TrackTargetEdge>
HWY_NOINLINE void interseq_dp(SequenceView query,
                              const u8 *HWY_RESTRICT packed,
                              usize physical_count,
                              usize extent,
                              Score *HWY_RESTRICT row,
                              Score *HWY_RESTRICT vertical,
                              const u32 *HWY_RESTRICT lengths,
                              kernels::Endpoint<Score> *HWY_RESTRICT target_edges,
                              kernels::Endpoint<Score> *HWY_RESTRICT anywhere,
                              const LaneOps<Score> &HWY_RESTRICT ops,
                              bool local) {
  constexpr usize chains = 2;
  using D = typename LaneOps<Score>::D;
  using DU = typename LaneOps<Score>::DU;
  using U = typename LaneOps<Score>::U;
  using V = Vec<Score>;
  constexpr usize max_lanes = D{}.MaxLanes();
  const DU du;
  const usize lanes = hn::Lanes(ops.d);
  const auto profiles = kernels::make_profiles(ops.params);

  for (usize first_lane = 0; first_lane < physical_count; first_lane += chains * lanes) {
    V best_score[chains];
    V best_query[chains];
    V best_target[chains];
    for (usize chain = 0; chain < chains; ++chain) {
      best_score[chain] = hn::Set(ops.d, ops.params.origin);
      best_query[chain] = hn::Zero(ops.d);
      best_target[chain] = hn::Zero(ops.d);
    }

    for (usize query_position = 1; query_position <= query.size(); ++query_position) {
      const auto substitution_profile = ops.profile(profiles.data(), query[query_position - 1]);
      const auto boundary = hn::Set(ops.d, ops.params.query_boundary(query_position));
      const auto query_coordinate = hn::BitCast(ops.d, hn::Set(du, static_cast<U>(query_position)));
      V northwest[chains];
      V west[chains];
      V horizontal[chains];
      for (usize chain = 0; chain < chains; ++chain) {
        const usize offset = chain * lanes;
        northwest[chain] = hn::LoadU(ops.d, row + first_lane + offset);
        west[chain] = boundary;
        horizontal[chain] = ops.neg_inf;
        hn::StoreU(boundary, ops.d, row + first_lane + offset);
      }

      const u8 *target = packed + first_lane;
      Score *cell = row + first_lane + physical_count;
      Score *vertical_cell = LinearGap ? nullptr : vertical + first_lane + physical_count;
      usize target_position = 0;
      while (target_position < extent) {
        const usize target_begin = target_position;
        const usize target_end =
            WideCoordinates
                ? target_begin + std::min(extent - target_begin,
                                          static_cast<usize>(std::numeric_limits<U>::max()))
                : extent;
        V row_score[chains];
        V row_target[chains];
        for (usize chain = 0; chain < chains; ++chain) {
          row_score[chain] = ops.neg_inf;
          row_target[chain] = hn::Zero(ops.d);
        }

        for (; target_position < target_end; ++target_position) {
          const usize coordinate =
              WideCoordinates ? target_position - target_begin + 1 : target_position + 1;
          const auto target_coordinate =
              hn::BitCast(ops.d, hn::Set(du, static_cast<U>(coordinate)));
          for (usize chain = 0; chain < chains; ++chain) {
            const usize offset = chain * lanes;
            const auto north = hn::LoadU(ops.d, cell + offset);
            const auto target_vector = hn::LoadU(ops.d8, target + offset);
            const auto diagonal = ops.add(
                northwest[chain], ops.profile_substitution(target_vector, substitution_profile));
            V gap;
            if constexpr (LinearGap) {
              gap = ops.add(hn::Max(north, west[chain]), ops.open);
            } else {
              const auto deletion = ops.gap(north, hn::LoadU(ops.d, vertical_cell + offset));
              horizontal[chain] = ops.gap(west[chain], horizontal[chain]);
              hn::StoreU(deletion, ops.d, vertical_cell + offset);
              gap = hn::Max(deletion, horizontal[chain]);
            }
            const auto score = ops.restart(hn::Max(diagonal, gap));
            hn::StoreU(score, ops.d, cell + offset);

            const auto improved = hn::Gt(score, row_score[chain]);
            row_score[chain] = hn::IfThenElse(improved, score, row_score[chain]);
            row_target[chain] = hn::IfThenElse(improved, target_coordinate, row_target[chain]);
            northwest[chain] = north;
            west[chain] = score;
          }
          target += physical_count;
          cell += physical_count;
          if constexpr (!LinearGap) {
            vertical_cell += physical_count;
          }
        }

        if constexpr (WideCoordinates) {
          HWY_ALIGN std::array<Score, chains * max_lanes> scores;
          HWY_ALIGN std::array<U, chains * max_lanes> target_coordinates;
          for (usize chain = 0; chain < chains; ++chain) {
            hn::StoreU(row_score[chain], ops.d, scores.data() + chain * max_lanes);
            hn::StoreU(hn::BitCast(du, row_target[chain]),
                       du,
                       target_coordinates.data() + chain * max_lanes);
          }
          for (usize chain = 0; chain < chains; ++chain) {
            for (usize vector_lane = 0; vector_lane < lanes; ++vector_lane) {
              const usize lane = first_lane + chain * lanes + vector_lane;
              const usize stored = chain * max_lanes + vector_lane;
              const kernels::Endpoint<Score> candidate{
                  scores[stored],
                  static_cast<u32>(query_position),
                  static_cast<u32>(target_begin + target_coordinates[stored])};
              if (kernels::better(candidate, anywhere[lane])) {
                anywhere[lane] = candidate;
              }
            }
          }
        } else {
          for (usize chain = 0; chain < chains; ++chain) {
            const auto improved = hn::Gt(row_score[chain], best_score[chain]);
            best_score[chain] = hn::IfThenElse(improved, row_score[chain], best_score[chain]);
            best_query[chain] = hn::IfThenElse(improved, query_coordinate, best_query[chain]);
            best_target[chain] = hn::IfThenElse(improved, row_target[chain], best_target[chain]);
          }
        }
      }

      if constexpr (TrackTargetEdge) {
        for (usize local_lane = 0; local_lane < chains * lanes; ++local_lane) {
          const usize lane = first_lane + local_lane;
          const Score physical = row[static_cast<usize>(lengths[lane]) * physical_count + lane];
          const kernels::Endpoint<Score> candidate{
              physical, static_cast<u32>(query_position), lengths[lane]};
          if (kernels::better(candidate, target_edges[lane])) {
            target_edges[lane] = candidate;
          }
        }
      }
    }

    if constexpr (!WideCoordinates) {
      if (local) {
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
      arena.allocate_span<kernels::Endpoint<Score>>(track_target_edge ? physical_count : 0);
  auto anywhere = arena.allocate_span<kernels::Endpoint<Score>>(local ? physical_count : 0);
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
  const auto run_dp = [&]<bool LinearGap, bool WideCoordinates, bool TrackTargetEdge> {
    interseq_dp<Score, LinearGap, WideCoordinates, TrackTargetEdge>(query,
                                                                    packed.data(),
                                                                    physical_count,
                                                                    extent,
                                                                    row.data(),
                                                                    vertical.data(),
                                                                    lengths.data(),
                                                                    target_edges.data(),
                                                                    anywhere.data(),
                                                                    ops,
                                                                    local);
  };
  if constexpr (std::is_same_v<Score, i16>) {
    if (wide_coordinates) {
      ops.linear_gap ? run_dp.template operator()<true, true, false>()
                     : run_dp.template operator()<false, true, false>();
    } else if (ops.linear_gap) {
      track_target_edge ? run_dp.template operator()<true, false, true>()
                        : run_dp.template operator()<true, false, false>();
    } else {
      track_target_edge ? run_dp.template operator()<false, false, true>()
                        : run_dp.template operator()<false, false, false>();
    }
  } else if (ops.linear_gap) {
    track_target_edge ? run_dp.template operator()<true, false, true>()
                      : run_dp.template operator()<true, false, false>();
  } else {
    track_target_edge ? run_dp.template operator()<false, false, true>()
                      : run_dp.template operator()<false, false, false>();
  }

  for (usize lane = 0; lane < targets.size(); ++lane) {
    kernels::Endpoint<Score> query_edge{row[lane], static_cast<u32>(query.size()), 0};
    if (mode == AlignmentMode::SemiGlobalQueryFixed || mode == AlignmentMode::SemiGlobalOverlap) {
      for (usize position = 1; position <= lengths[lane]; ++position) {
        const kernels::Endpoint<Score> candidate{row[position * physical_count + lane],
                                                 static_cast<u32>(query.size()),
                                                 static_cast<u32>(position)};
        if (kernels::better(candidate, query_edge)) {
          query_edge = candidate;
        }
      }
    }
    kernels::Endpoint<Score> anywhere_result{ops.params.origin, 0, 0};
    if (local) {
      anywhere_result = anywhere[lane];
    }
    kernels::Endpoint<Score> target_edge{
        ops.params.target_boundary(lengths[lane]), 0, lengths[lane]};
    if (track_target_edge) {
      target_edge = target_edges[lane];
    }
    const kernels::Endpoint<Score> corner{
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
