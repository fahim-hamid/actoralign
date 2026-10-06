#include <algorithm>
#include <limits>
#include <type_traits>

#include "align/internal.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/kernels/scan.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

inline constexpr usize kScanBlockRows = 1024;

template <typename Score, bool Local, bool Linear>
HWY_NOINLINE void scan_dp(SequenceView query,
                          std::span<const SequenceView> targets,
                          const ScoreScheme &scoring,
                          std::span<AlignmentScore> output,
                          AlignmentMode mode,
                          Arena &arena) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  const ArenaFrame frame(arena);
  const LaneOps<Score> ops(scoring, Local ? AlignmentMode::Local : mode);
  const bool track_query_edge = !Local && (mode == AlignmentMode::SemiGlobalQueryFixed ||
                                           mode == AlignmentMode::SemiGlobalOverlap);
  const bool track_target_edge = !Local && (mode == AlignmentMode::SemiGlobalTargetFixed ||
                                            mode == AlignmentMode::SemiGlobalOverlap);
  const usize lanes = hn::Lanes(ops.d);
  const usize block_rows = std::min(query.size(), kScanBlockRows);
  const usize segments = (block_rows + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize blocks = (query.size() + kScanBlockRows - 1) / kScanBlockRows;
  const auto profiles = kernels::make_profiles(ops.params);
  usize maximum_target = 0;
  for (const SequenceView target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  auto previous = arena.allocate_span<Score>(values);
  auto current = arena.allocate_span<Score>(values);
  auto intermediate = arena.allocate_span<Score>(values);
  auto gap_state = arena.allocate_span<Score>(Linear ? 0 : values);
  auto boundary = arena.allocate_span<Score>(blocks > 1 ? maximum_target + 1 : 0);
  auto query_gap_boundary = arena.allocate_span<Score>(blocks > 1 ? maximum_target + 1 : 0);
  auto packed_query = arena.allocate_span<u8>(blocks * values);
  std::fill(packed_query.begin(), packed_query.end(), kernels::kProfilePadKey);
  for (usize block = 0; block < blocks; ++block) {
    const usize begin = block * kScanBlockRows;
    const usize rows = std::min(kScanBlockRows, query.size() - begin);
    const usize segments = (rows + lanes - 1) / lanes;
    for (usize local = 0; local < rows; ++local) {
      packed_query[block * values + (local % segments) * lanes + local / segments] =
          kernels::query_key(query[begin + local]);
    }
  }

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (target.empty()) {
      output[target_index] = {};
      continue;
    }
    if (blocks > 1) {
      for (usize position = 0; position <= target.size(); ++position) {
        boundary[position] = ops.params.target_boundary(position);
        query_gap_boundary[position] = static_cast<Score>(
            std::max<i64>(std::numeric_limits<Score>::lowest(),
                          static_cast<i64>(boundary[position]) + ops.params.open));
      }
    }

    kernels::Endpoint<Score> anywhere{ops.params.origin, 0, 0};
    kernels::Endpoint<Score> query_edge{
        ops.params.query_boundary(query.size()), static_cast<u32>(query.size()), 0};
    kernels::Endpoint<Score> target_edge{
        ops.params.target_boundary(target.size()), 0, static_cast<u32>(target.size())};

    for (usize block = 0; block < blocks; ++block) {
      const usize query_begin = block * kScanBlockRows;
      const usize query_rows = std::min(kScanBlockRows, query.size() - query_begin);
      const usize segments = (query_rows + lanes - 1) / lanes;
      const usize bottom_index = query_rows - 1;
      const usize bottom_offset = (bottom_index % segments) * lanes + bottom_index / segments;
      std::fill(previous.begin(), previous.end(), ops.params.neg_inf);
      for (usize local = 0; local < query_rows; ++local) {
        previous[(local % segments) * lanes + local / segments] =
            ops.params.query_boundary(query_begin + local + 1);
      }
      if constexpr (!Linear) {
        std::fill(gap_state.begin(), gap_state.end(), ops.params.neg_inf);
      }

      Score top_left = blocks > 1 ? boundary[0] : ops.params.target_boundary(0);
      for (usize target_position = 1; target_position <= target.size(); ++target_position) {
        const Score top =
            blocks > 1 ? boundary[target_position] : ops.params.target_boundary(target_position);
        Score top_gap;
        Score *bottom_gap = nullptr;
        if (blocks > 1) {
          top_gap = query_gap_boundary[target_position];
          bottom_gap = &query_gap_boundary[target_position];
        } else {
          top_gap = static_cast<Score>(std::max<i64>(std::numeric_limits<Score>::lowest(),
                                                     static_cast<i64>(top) + ops.params.open));
        }
        const auto substitution_profile = ops.profile(profiles.data(), target[target_position - 1]);
        auto diagonal =
            hn::Slide1Up(ops.d, hn::LoadU(ops.d, previous.data() + (segments - 1) * lanes));
        diagonal = hn::InsertLane(diagonal, 0, top_left);
        auto query_gap = hn::InsertLane(ops.neg_inf, 0, top_gap);
        auto score = ops.neg_inf;

        for (usize segment = 0; segment < segments; ++segment) {
          const usize offset = segment * lanes;
          const auto north = hn::LoadU(ops.d, previous.data() + offset);
          const auto substitution = ops.profile_substitution(
              hn::LoadU(ops.d8, packed_query.data() + block * values + offset),
              substitution_profile);
          const auto diagonal_score = ops.add(diagonal, substitution);
          typename LaneOps<Score>::V target_gap;
          if constexpr (Linear) {
            target_gap = ops.add(north, ops.open);
          } else {
            target_gap = ops.gap(north, hn::LoadU(ops.d, gap_state.data() + offset));
            hn::StoreU(target_gap, ops.d, gap_state.data() + offset);
          }
          score = hn::Max(diagonal_score, hn::Max(target_gap, query_gap));
          if constexpr (Local && std::is_same_v<Score, i32>)
            score = hn::Max(score, ops.restart_floor);
          if constexpr (Linear) {
            query_gap = ops.add(score, ops.open);
          } else {
            query_gap = ops.gap(score, query_gap);
          }
          hn::StoreU(score, ops.d, intermediate.data() + offset);
          diagonal = north;
        }

        // Prefix propagation between stripes, followed by the correction sweep.
        auto endpoints = query_gap;
        for (usize distance = 1; distance < lanes; distance *= 2) {
          auto shifted = hn::SlideUpLanes(ops.d, endpoints, distance);
          shifted = hn::IfThenElse(hn::FirstN(ops.d, distance), ops.neg_inf, shifted);
          const i64 penalty64 = static_cast<i64>(std::max(ops.params.open, ops.params.extend)) *
                                static_cast<i64>(segments * distance);
          const Score penalty = static_cast<Score>(std::clamp<i64>(
              penalty64, std::numeric_limits<Score>::lowest(), std::numeric_limits<Score>::max()));
          endpoints = hn::Max(endpoints, ops.add(shifted, hn::Set(ops.d, penalty)));
        }

        auto carry = hn::Slide1Up(ops.d, endpoints);
        carry = hn::InsertLane(carry, 0, ops.params.neg_inf);
        auto column_best = ops.neg_inf;
        for (usize segment = 0; segment < segments; ++segment) {
          const usize offset = segment * lanes;
          score = hn::Max(hn::LoadU(ops.d, intermediate.data() + offset), carry);
          hn::StoreU(score, ops.d, current.data() + offset);
          if constexpr (Local)
            column_best = hn::Max(column_best, score);
          if constexpr (Linear) {
            carry = ops.add(score, ops.open);
          } else {
            carry = ops.gap(score, carry);
          }
          if (bottom_gap != nullptr && segment == bottom_index % segments) {
            *bottom_gap = hn::ExtractLane(carry, bottom_index / segments);
          }
        }
        std::swap(previous, current);
        const Score bottom = previous[bottom_offset];
        if (blocks > 1) {
          boundary[target_position] = bottom;
        }
        top_left = top;

        if constexpr (Local) {
          const Score maximum = hn::ReduceMax(ops.d, column_best);
          if (maximum >= anywhere.score) {
            const auto wanted = hn::Set(ops.d, maximum);
            usize local_query = std::numeric_limits<usize>::max();
            for (usize segment = 0; segment < segments; ++segment) {
              const auto equal =
                  hn::Eq(hn::LoadU(ops.d, previous.data() + segment * lanes), wanted);
              const intptr_t lane = hn::FindFirstTrue(ops.d, equal);
              if (lane >= 0)
                local_query =
                    std::min(local_query, static_cast<usize>(lane) * segments + segment + 1);
            }
            const kernels::Endpoint<Score> candidate{maximum,
                                                     static_cast<u32>(query_begin + local_query),
                                                     static_cast<u32>(target_position)};
            if (kernels::better(candidate, anywhere)) {
              anywhere = candidate;
            }
          }
        }
        if (block + 1 == blocks && track_query_edge) {
          const kernels::Endpoint<Score> bottom_candidate{
              bottom, static_cast<u32>(query.size()), static_cast<u32>(target_position)};
          if (kernels::better(bottom_candidate, query_edge)) {
            query_edge = bottom_candidate;
          }
        }
      }
      if (blocks > 1) {
        boundary[0] = ops.params.query_boundary(query_begin + query_rows);
      }

      if (track_target_edge) {
        for (usize segment = 0; segment < segments; ++segment) {
          for (usize lane = 0; lane < lanes; ++lane) {
            const usize local = lane * segments + segment + 1;
            const kernels::Endpoint<Score> candidate{previous[segment * lanes + lane],
                                                     static_cast<u32>(query_begin + local),
                                                     static_cast<u32>(target.size())};
            if (kernels::better(candidate, target_edge)) {
              target_edge = candidate;
            }
          }
        }
      }
    }

    const Score corner_score =
        blocks > 1
            ? boundary[target.size()]
            : previous[((query.size() - 1) % segments) * lanes + (query.size() - 1) / segments];
    const kernels::Endpoint<Score> corner{
        corner_score, static_cast<u32>(query.size()), static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(ops.params, anywhere, query_edge, target_edge, corner);
  }
}

template <typename Score>
void scan_kernel(SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 std::span<AlignmentScore> output,
                 AlignmentMode mode,
                 Arena &arena) {
  const auto run = [&]<bool Local, bool Linear>() {
    scan_dp<Score, Local, Linear>(query, targets, scoring, output, mode, arena);
  };
  const bool linear = scoring.gap_open == scoring.gap_extend;
  if (mode == AlignmentMode::Local) {
    linear ? run.template operator()<true, true>() : run.template operator()<true, false>();
  } else {
    linear ? run.template operator()<false, true>() : run.template operator()<false, false>();
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void scan_width(SequenceView query,
                std::span<const SequenceView> targets,
                const ScoreScheme &scoring,
                AlignmentMode mode,
                Arena &arena,
                std::span<AlignmentScore> output) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  if (query.empty() || targets.empty()) {
    std::fill_n(output.begin(), targets.size(), AlignmentScore{});
    return;
  }
  static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
  HWY_EXPORT_T(ScanDispatch, scan_kernel<Score>);
  HWY_DYNAMIC_DISPATCH_T(ScanDispatch)(query, targets, scoring, output, mode, arena);
}

void scan_i16(SequenceView query,
              std::span<const SequenceView> targets,
              const ScoreScheme &scoring,
              AlignmentMode mode,
              Arena &arena,
              std::span<AlignmentScore> output) {
  scan_width<i16>(query, targets, scoring, mode, arena, output);
}

void scan_i32(SequenceView query,
              std::span<const SequenceView> targets,
              const ScoreScheme &scoring,
              AlignmentMode mode,
              Arena &arena,
              std::span<AlignmentScore> output) {
  scan_width<i32>(query, targets, scoring, mode, arena, output);
}
} // namespace actoralign
#endif
