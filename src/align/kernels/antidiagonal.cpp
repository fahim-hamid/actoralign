#include <algorithm>
#include <limits>
#include <type_traits>

#include "align/internal.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/kernels/antidiagonal.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

template <typename Score>
struct AntiState {
  std::span<Score> diagonal_minus_two;
  std::span<Score> diagonal_minus_one;
  std::span<Score> diagonal_current;
  std::span<Score> target_gap_previous;
  std::span<Score> target_gap_current;
  std::span<Score> query_gap_previous;
  std::span<Score> query_gap_current;
  std::span<u8> query_keys;
  std::span<u8> reversed_target;
};

template <typename Score, bool Local, bool Linear, bool Padded>
HWY_INLINE typename LaneOps<Score>::V sweep_block(usize query_position,
                                                  usize reversed_begin,
                                                  AntiState<Score> &state,
                                                  const LaneOps<Score> &ops) noexcept {
  const auto query = hn::LoadU(ops.d8, state.query_keys.data() + query_position - 1);
  const auto target = hn::LoadU(ops.d8, state.reversed_target.data() + reversed_begin);
  const auto substitution =
      Padded ? ops.padded_substitution(query, target) : ops.substitution(query, target);
  const auto diagonal =
      ops.add(hn::LoadU(ops.d, state.diagonal_minus_two.data() + query_position - 1), substitution);
  typename LaneOps<Score>::V target_gap;
  typename LaneOps<Score>::V query_gap;
  if constexpr (Linear) {
    target_gap =
        ops.add(hn::LoadU(ops.d, state.diagonal_minus_one.data() + query_position), ops.open);
    query_gap =
        ops.add(hn::LoadU(ops.d, state.diagonal_minus_one.data() + query_position - 1), ops.open);
  } else {
    target_gap = ops.gap(hn::LoadU(ops.d, state.diagonal_minus_one.data() + query_position),
                         hn::LoadU(ops.d, state.target_gap_previous.data() + query_position));
    query_gap = ops.gap(hn::LoadU(ops.d, state.diagonal_minus_one.data() + query_position - 1),
                        hn::LoadU(ops.d, state.query_gap_previous.data() + query_position - 1));
    hn::StoreU(target_gap, ops.d, state.target_gap_current.data() + query_position);
    hn::StoreU(query_gap, ops.d, state.query_gap_current.data() + query_position);
  }
  const auto score = ops.template clamp<Local>(hn::Max(diagonal, hn::Max(query_gap, target_gap)));
  hn::StoreU(score, ops.d, state.diagonal_current.data() + query_position);
  return score;
}

template <typename Score, bool Local, bool Linear>
HWY_INLINE typename LaneOps<Score>::V sweep_diagonal(usize query_begin,
                                                     usize query_end,
                                                     usize diagonal_index,
                                                     usize target_size,
                                                     AntiState<Score> &state,
                                                     const LaneOps<Score> &ops) noexcept {
  auto diagonal_best = ops.neg_inf;
  const usize lanes = hn::Lanes(ops.d);
  usize query_position = query_begin;
  for (; query_position + lanes - 1 <= query_end; query_position += lanes) {
    const usize reversed_begin = target_size - (diagonal_index - query_position);
    const auto score =
        sweep_block<Score, Local, Linear, false>(query_position, reversed_begin, state, ops);
    if constexpr (Local) {
      diagonal_best = hn::Max(diagonal_best, score);
    }
  }
  if (query_position <= query_end) {
    const usize reversed_begin = target_size - (diagonal_index - query_position);
    const auto score =
        sweep_block<Score, Local, Linear, true>(query_position, reversed_begin, state, ops);
    if constexpr (Local) {
      diagonal_best = hn::Max(diagonal_best, score);
    }
  }
  return diagonal_best;
}

template <typename Score, bool Local>
HWY_INLINE typename LaneOps<Score>::V sweep_diagonal_dispatch(usize query_begin,
                                                              usize query_end,
                                                              usize diagonal_index,
                                                              usize target_size,
                                                              AntiState<Score> &state,
                                                              const LaneOps<Score> &ops) noexcept {
  if (ops.linear_gap) {
    return sweep_diagonal<Score, Local, true>(
        query_begin, query_end, diagonal_index, target_size, state, ops);
  }
  return sweep_diagonal<Score, Local, false>(
      query_begin, query_end, diagonal_index, target_size, state, ops);
}

template <typename Score>
void antidiagonal_kernel(SequenceView query,
                         std::span<const SequenceView> targets,
                         const ScoreScheme &scoring,
                         std::span<AlignmentScore> output,
                         AlignmentMode mode,
                         Arena &arena) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  const ArenaFrame frame(arena);
  const LaneOps<Score> ops(scoring, mode);
  const usize lanes = hn::Lanes(ops.d);
  const usize score_values = query.size() + lanes + 1;
  usize maximum_target = 0;
  for (const SequenceView target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  AntiState<Score> state{
      .diagonal_minus_two = arena.allocate_span<Score>(score_values),
      .diagonal_minus_one = arena.allocate_span<Score>(score_values),
      .diagonal_current = arena.allocate_span<Score>(score_values),
      .target_gap_previous = arena.allocate_span<Score>(ops.linear_gap ? 0 : score_values),
      .target_gap_current = arena.allocate_span<Score>(ops.linear_gap ? 0 : score_values),
      .query_gap_previous = arena.allocate_span<Score>(ops.linear_gap ? 0 : score_values),
      .query_gap_current = arena.allocate_span<Score>(ops.linear_gap ? 0 : score_values),
      .query_keys = arena.allocate_span<u8>(query.size() + lanes),
      .reversed_target = arena.allocate_span<u8>(maximum_target + lanes),
  };
  std::fill(state.query_keys.begin(), state.query_keys.end(), kernels::kQueryPadKey);
  for (usize index = 0; index < query.size(); ++index) {
    state.query_keys[index] = kernels::query_key(query[index]);
  }

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (target.empty()) {
      const SequenceView one[] = {target};
      scalar(query, one, scoring, mode, arena, output.subspan(target_index, 1));
      continue;
    }
    std::fill(state.reversed_target.begin(), state.reversed_target.end(), kernels::kTargetPadKey);
    for (usize index = 0; index < target.size(); ++index) {
      state.reversed_target[index] = kernels::target_key(target[target.size() - 1 - index]);
    }
    std::fill(state.diagonal_minus_two.begin(), state.diagonal_minus_two.end(), ops.params.neg_inf);
    std::fill(state.diagonal_minus_one.begin(), state.diagonal_minus_one.end(), ops.params.neg_inf);
    std::fill(state.diagonal_current.begin(), state.diagonal_current.end(), ops.params.neg_inf);
    if (!ops.linear_gap) {
      std::fill(
          state.target_gap_previous.begin(), state.target_gap_previous.end(), ops.params.neg_inf);
      std::fill(
          state.target_gap_current.begin(), state.target_gap_current.end(), ops.params.neg_inf);
      std::fill(
          state.query_gap_previous.begin(), state.query_gap_previous.end(), ops.params.neg_inf);
      std::fill(state.query_gap_current.begin(), state.query_gap_current.end(), ops.params.neg_inf);
    }

    state.diagonal_minus_two[0] = ops.params.origin;
    state.diagonal_minus_one[0] = ops.params.target_boundary(1);
    state.diagonal_minus_one[1] = ops.params.query_boundary(1);

    kernels::Candidate<Score> anywhere{ops.params.origin, 0, 0};
    kernels::Candidate<Score> query_edge{
        ops.params.query_boundary(query.size()), static_cast<u32>(query.size()), 0};
    kernels::Candidate<Score> target_edge{
        ops.params.target_boundary(target.size()), 0, static_cast<u32>(target.size())};

    for (usize diagonal_index = 2; diagonal_index <= query.size() + target.size();
         ++diagonal_index) {
      if (diagonal_index <= target.size()) {
        state.diagonal_current[0] = ops.params.target_boundary(diagonal_index);
        if (!ops.linear_gap) {
          state.target_gap_current[0] = ops.params.neg_inf;
          state.query_gap_current[0] = ops.params.neg_inf;
        }
      }
      const usize query_begin =
          std::max<usize>(1, diagonal_index > target.size() ? diagonal_index - target.size() : 1);
      const usize query_end = std::min(query.size(), diagonal_index - 1);
      const auto diagonal_best =
          mode == AlignmentMode::Local
              ? sweep_diagonal_dispatch<Score, true>(
                    query_begin, query_end, diagonal_index, target.size(), state, ops)
              : sweep_diagonal_dispatch<Score, false>(
                    query_begin, query_end, diagonal_index, target.size(), state, ops);
      if (diagonal_index <= query.size()) {
        state.diagonal_current[diagonal_index] = ops.params.query_boundary(diagonal_index);
        if (!ops.linear_gap) {
          state.target_gap_current[diagonal_index] = ops.params.neg_inf;
          state.query_gap_current[diagonal_index] = ops.params.neg_inf;
        }
      }

      if (mode == AlignmentMode::Local) {
        if (query_begin <= query_end) {
          const Score maximum = hn::ReduceMax(ops.d, diagonal_best);
          if (maximum >= anywhere.score) {
            const auto wanted = hn::Set(ops.d, maximum);
            usize found_query = std::numeric_limits<usize>::max();
            for (usize position = query_begin; position <= query_end; position += lanes) {
              const auto equal =
                  hn::Eq(hn::LoadU(ops.d, state.diagonal_current.data() + position), wanted);
              const intptr_t lane = hn::FindFirstTrue(ops.d, equal);
              if (lane >= 0) {
                found_query = position + static_cast<usize>(lane);
                break;
              }
            }
            const kernels::Candidate<Score> candidate{
                maximum,
                static_cast<u32>(found_query),
                static_cast<u32>(diagonal_index - found_query)};
            if (kernels::better(candidate, anywhere)) {
              anywhere = candidate;
            }
          }
        }
      }
      if ((mode == AlignmentMode::SemiGlobalQueryFixed ||
           mode == AlignmentMode::SemiGlobalOverlap) &&
          diagonal_index >= query.size() + 1) {
        const kernels::Candidate<Score> candidate{state.diagonal_current[query.size()],
                                                  static_cast<u32>(query.size()),
                                                  static_cast<u32>(diagonal_index - query.size())};
        if (kernels::better(candidate, query_edge)) {
          query_edge = candidate;
        }
      }
      if ((mode == AlignmentMode::SemiGlobalTargetFixed ||
           mode == AlignmentMode::SemiGlobalOverlap) &&
          diagonal_index >= target.size() + 1) {
        const usize query_position = diagonal_index - target.size();
        const kernels::Candidate<Score> candidate{state.diagonal_current[query_position],
                                                  static_cast<u32>(query_position),
                                                  static_cast<u32>(target.size())};
        if (kernels::better(candidate, target_edge)) {
          target_edge = candidate;
        }
      }

      std::swap(state.diagonal_minus_two, state.diagonal_minus_one);
      std::swap(state.diagonal_minus_one, state.diagonal_current);
      std::swap(state.target_gap_previous, state.target_gap_current);
      std::swap(state.query_gap_previous, state.query_gap_current);
    }

    const kernels::Candidate<Score> corner{state.diagonal_minus_one[query.size()],
                                           static_cast<u32>(query.size()),
                                           static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(ops.params, anywhere, query_edge, target_edge, corner);
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void antidiagonal_width(SequenceView query,
                        std::span<const SequenceView> targets,
                        const ScoreScheme &scoring,
                        AlignmentMode mode,
                        Arena &arena,
                        std::span<AlignmentScore> output) {
  if (query.empty()) {
    scalar(query, targets, scoring, mode, arena, output);
  } else {
    static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
    HWY_EXPORT_T(AntidiagonalDispatch, antidiagonal_kernel<Score>);
    HWY_DYNAMIC_DISPATCH_T(AntidiagonalDispatch)(query, targets, scoring, output, mode, arena);
  }
}

void antidiagonal_i16(SequenceView query,
                      std::span<const SequenceView> targets,
                      const ScoreScheme &scoring,
                      AlignmentMode mode,
                      Arena &arena,
                      std::span<AlignmentScore> output) {
  antidiagonal_width<i16>(query, targets, scoring, mode, arena, output);
}

void antidiagonal_i32(SequenceView query,
                      std::span<const SequenceView> targets,
                      const ScoreScheme &scoring,
                      AlignmentMode mode,
                      Arena &arena,
                      std::span<AlignmentScore> output) {
  antidiagonal_width<i32>(query, targets, scoring, mode, arena, output);
}
} // namespace actoralign
#endif
