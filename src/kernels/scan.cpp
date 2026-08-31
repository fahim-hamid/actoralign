#include <algorithm>
#include <limits>
#include <type_traits>

#include "kernels.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "kernels/scan.cpp"
#include "hwy/foreach_target.h"
#include "hwy/highway.h"
#include "kernels/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

inline constexpr usize kScanBlockRows = 1024;

template <typename Score>
struct ScanState {
  usize lanes;
  usize segments;
  std::span<Score> previous;
  std::span<Score> current;
  std::span<Score> intermediate;
  std::span<Score> gap_state;
};

template <typename Score, bool Local, bool Linear>
HWY_INLINE typename LaneOps<Score>::V scan_column(ScanState<Score> &state,
                                                  const u8 *HWY_RESTRICT query_keys,
                                                  Score top_left,
                                                  Score top_query_gap,
                                                  usize bottom_index,
                                                  Score *bottom_query_gap,
                                                  typename LaneOps<Score>::V8 target_key,
                                                  const LaneOps<Score> &ops) noexcept {
  auto diagonal = hn::Slide1Up(
      ops.d, hn::LoadU(ops.d, state.previous.data() + (state.segments - 1) * state.lanes));
  diagonal = hn::InsertLane(diagonal, 0, top_left);
  auto query_gap = hn::InsertLane(ops.neg_inf, 0, top_query_gap);
  auto score = ops.neg_inf;

  for (usize segment = 0; segment < state.segments; ++segment) {
    const usize offset = segment * state.lanes;
    const auto north = hn::LoadU(ops.d, state.previous.data() + offset);
    const auto substitution = ops.substitution(hn::LoadU(ops.d8, query_keys + offset), target_key);
    const auto diagonal_score = ops.add(diagonal, substitution);
    typename LaneOps<Score>::V target_gap;
    if constexpr (Linear) {
      target_gap = ops.add(north, ops.open);
    } else {
      target_gap = ops.gap(north, hn::LoadU(ops.d, state.gap_state.data() + offset));
      hn::StoreU(target_gap, ops.d, state.gap_state.data() + offset);
    }
    score = ops.template clamp<Local>(hn::Max(diagonal_score, hn::Max(target_gap, query_gap)));
    if constexpr (Linear) {
      query_gap = ops.add(score, ops.open);
    } else {
      query_gap = ops.gap(score, query_gap);
    }
    hn::StoreU(score, ops.d, state.intermediate.data() + offset);
    diagonal = north;
  }

  auto endpoints = query_gap;
  for (usize distance = 1; distance < state.lanes; distance *= 2) {
    auto shifted = hn::SlideUpLanes(ops.d, endpoints, distance);
    shifted = hn::IfThenElse(hn::FirstN(ops.d, distance), ops.neg_inf, shifted);
    const i64 penalty64 =
        static_cast<i64>(ops.params.extend) * static_cast<i64>(state.segments * distance);
    const Score penalty = static_cast<Score>(std::clamp<i64>(
        penalty64, std::numeric_limits<Score>::lowest(), std::numeric_limits<Score>::max()));
    endpoints = hn::Max(endpoints, ops.add(shifted, hn::Set(ops.d, penalty)));
  }

  auto carry = hn::Slide1Up(ops.d, endpoints);
  carry = hn::InsertLane(carry, 0, ops.params.neg_inf);
  auto column_best = ops.neg_inf;
  for (usize segment = 0; segment < state.segments; ++segment) {
    const usize offset = segment * state.lanes;
    score = hn::Max(hn::LoadU(ops.d, state.intermediate.data() + offset), carry);
    hn::StoreU(score, ops.d, state.current.data() + offset);
    if constexpr (Local) {
      column_best = hn::Max(column_best, score);
    }
    if constexpr (Linear) {
      carry = ops.add(score, ops.open);
    } else {
      carry = ops.gap(score, carry);
    }
    if (bottom_query_gap != nullptr && segment == bottom_index % state.segments) {
      *bottom_query_gap = hn::ExtractLane(carry, bottom_index / state.segments);
    }
  }
  std::swap(state.previous, state.current);
  return column_best;
}

template <typename Score, bool Local>
HWY_INLINE typename LaneOps<Score>::V scan_column_dispatch(ScanState<Score> &state,
                                                           const u8 *HWY_RESTRICT query_keys,
                                                           Score top_left,
                                                           Score top_query_gap,
                                                           usize bottom_index,
                                                           Score *bottom_query_gap,
                                                           typename LaneOps<Score>::V8 target_key,
                                                           const LaneOps<Score> &ops) noexcept {
  if (ops.linear_gap) {
    return scan_column<Score, Local, true>(state,
                                           query_keys,
                                           top_left,
                                           top_query_gap,
                                           bottom_index,
                                           bottom_query_gap,
                                           target_key,
                                           ops);
  }
  return scan_column<Score, Local, false>(
      state, query_keys, top_left, top_query_gap, bottom_index, bottom_query_gap, target_key, ops);
}

template <typename Score>
[[nodiscard]] usize find_query(const ScanState<Score> &state,
                               Score wanted,
                               const LaneOps<Score> &ops) {
  const auto value = hn::Set(ops.d, wanted);
  usize best = std::numeric_limits<usize>::max();
  for (usize segment = 0; segment < state.segments; ++segment) {
    const auto equal =
        hn::Eq(hn::LoadU(ops.d, state.previous.data() + segment * state.lanes), value);
    const intptr_t lane = hn::FindFirstTrue(ops.d, equal);
    if (lane >= 0) {
      best = std::min(best, static_cast<usize>(lane) * state.segments + segment + 1);
    }
  }
  return best;
}

template <typename Score>
void scan_kernel(SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 std::span<AlignmentScore> output,
                 AlignmentMode mode,
                 Arena &arena) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  const ArenaFrame frame(arena);
  const LaneOps<Score> ops(scoring, mode);
  const usize lanes = hn::Lanes(ops.d);
  const usize block_rows = std::min(query.size(), kScanBlockRows);
  const usize segments = (block_rows + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize blocks = (query.size() + kScanBlockRows - 1) / kScanBlockRows;
  usize maximum_target = 0;
  for (const SequenceView target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  ScanState<Score> state{
      .lanes = lanes,
      .segments = segments,
      .previous = arena.allocate_span<Score>(values),
      .current = arena.allocate_span<Score>(values),
      .intermediate = arena.allocate_span<Score>(values),
      .gap_state = arena.allocate_span<Score>(ops.linear_gap ? 0 : values),
  };
  auto boundary = arena.allocate_span<Score>(blocks > 1 ? maximum_target + 1 : 0);
  auto query_gap_boundary = arena.allocate_span<Score>(blocks > 1 ? maximum_target + 1 : 0);
  auto packed_query = arena.allocate_span<u8>(blocks * values);
  std::fill(packed_query.begin(), packed_query.end(), kernels::kQueryPadKey);
  for (usize block = 0; block < blocks; ++block) {
    const usize begin = block * kScanBlockRows;
    const usize rows = std::min(kScanBlockRows, query.size() - begin);
    for (usize local = 0; local < rows; ++local) {
      packed_query[block * values + (local % segments) * lanes + local / segments] =
          kernels::query_key(query[begin + local]);
    }
  }

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (blocks > 1) {
      for (usize position = 0; position <= target.size(); ++position) {
        boundary[position] = ops.params.target_boundary(position);
        query_gap_boundary[position] = static_cast<Score>(
            std::max<i64>(std::numeric_limits<Score>::lowest(),
                          static_cast<i64>(boundary[position]) + ops.params.open));
      }
    }

    kernels::Candidate<Score> anywhere{ops.params.origin, 0, 0};
    kernels::Candidate<Score> query_edge{
        ops.params.query_boundary(query.size()), static_cast<u32>(query.size()), 0};
    kernels::Candidate<Score> target_edge{
        ops.params.target_boundary(target.size()), 0, static_cast<u32>(target.size())};

    for (usize block = 0; block < blocks; ++block) {
      const usize query_begin = block * kScanBlockRows;
      const usize query_rows = std::min(kScanBlockRows, query.size() - query_begin);
      const usize bottom_index = query_rows - 1;
      const usize bottom_offset = (bottom_index % segments) * lanes + bottom_index / segments;
      std::fill(state.previous.begin(), state.previous.end(), ops.params.neg_inf);
      for (usize local = 0; local < query_rows; ++local) {
        state.previous[(local % segments) * lanes + local / segments] =
            ops.params.query_boundary(query_begin + local + 1);
      }
      if (!ops.linear_gap) {
        std::fill(state.gap_state.begin(), state.gap_state.end(), ops.params.neg_inf);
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
        const auto target_vector =
            hn::Set(ops.d8, kernels::target_key(target[target_position - 1]));
        const auto column_best =
            mode == AlignmentMode::Local
                ? scan_column_dispatch<Score, true>(state,
                                                    packed_query.data() + block * values,
                                                    top_left,
                                                    top_gap,
                                                    bottom_index,
                                                    bottom_gap,
                                                    target_vector,
                                                    ops)
                : scan_column_dispatch<Score, false>(state,
                                                     packed_query.data() + block * values,
                                                     top_left,
                                                     top_gap,
                                                     bottom_index,
                                                     bottom_gap,
                                                     target_vector,
                                                     ops);
        const Score bottom = state.previous[bottom_offset];
        if (blocks > 1) {
          boundary[target_position] = bottom;
        }
        top_left = top;

        if (mode == AlignmentMode::Local) {
          const Score maximum = hn::ReduceMax(ops.d, column_best);
          if (maximum >= anywhere.score) {
            const usize local_query = find_query(state, maximum, ops);
            const kernels::Candidate<Score> candidate{maximum,
                                                      static_cast<u32>(query_begin + local_query),
                                                      static_cast<u32>(target_position)};
            if (kernels::better(candidate, anywhere)) {
              anywhere = candidate;
            }
          }
        }
        if (block + 1 == blocks && (mode == AlignmentMode::SemiGlobalQueryFixed ||
                                    mode == AlignmentMode::SemiGlobalOverlap)) {
          const kernels::Candidate<Score> bottom_candidate{
              bottom, static_cast<u32>(query.size()), static_cast<u32>(target_position)};
          if (kernels::better(bottom_candidate, query_edge)) {
            query_edge = bottom_candidate;
          }
        }
      }
      if (blocks > 1) {
        boundary[0] = ops.params.query_boundary(query_begin + query_rows);
      }

      if (mode == AlignmentMode::SemiGlobalTargetFixed ||
          mode == AlignmentMode::SemiGlobalOverlap) {
        for (usize segment = 0; segment < segments; ++segment) {
          for (usize lane = 0; lane < lanes; ++lane) {
            const usize local = lane * segments + segment + 1;
            const kernels::Candidate<Score> candidate{state.previous[segment * lanes + lane],
                                                      static_cast<u32>(query_begin + local),
                                                      static_cast<u32>(target.size())};
            if (kernels::better(candidate, target_edge)) {
              target_edge = candidate;
            }
          }
        }
      }
    }

    const Score corner_score = blocks > 1 ? boundary[target.size()]
                                          : state.previous[((query.size() - 1) % segments) * lanes +
                                                           (query.size() - 1) / segments];
    const kernels::Candidate<Score> corner{
        corner_score, static_cast<u32>(query.size()), static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(ops.params, anywhere, query_edge, target_edge, corner);
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void scan(SequenceView query,
          std::span<const SequenceView> targets,
          const ScoreScheme &scoring,
          AlignmentMode mode,
          Arena &arena,
          std::span<AlignmentScore> output) {
  if (query.empty()) {
    scalar(query, targets, scoring, mode, arena, output);
  } else {
    static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
    HWY_EXPORT_T(ScanDispatch, scan_kernel<Score>);
    HWY_DYNAMIC_DISPATCH_T(ScanDispatch)(query, targets, scoring, output, mode, arena);
  }
}

template void scan<i16>(SequenceView,
                        std::span<const SequenceView>,
                        const ScoreScheme &,
                        AlignmentMode,
                        Arena &,
                        std::span<AlignmentScore>);
template void scan<i32>(SequenceView,
                        std::span<const SequenceView>,
                        const ScoreScheme &,
                        AlignmentMode,
                        Arena &,
                        std::span<AlignmentScore>);
} // namespace actoralign
#endif
