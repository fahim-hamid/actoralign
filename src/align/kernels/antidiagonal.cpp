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

template <typename Score, bool Local, bool Linear>
HWY_NOINLINE void antidiagonal_dp(SequenceView query,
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
  const usize score_values = query.size() + lanes + 1;
  usize maximum_target = 0;
  for (const SequenceView target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  auto diagonal_minus_two = arena.allocate_span<Score>(score_values);
  auto diagonal_minus_one = arena.allocate_span<Score>(score_values);
  auto diagonal_current = arena.allocate_span<Score>(score_values);
  auto target_gap_previous = arena.allocate_span<Score>(Linear ? 0 : score_values);
  auto target_gap_current = arena.allocate_span<Score>(Linear ? 0 : score_values);
  auto query_gap_previous = arena.allocate_span<Score>(Linear ? 0 : score_values);
  auto query_gap_current = arena.allocate_span<Score>(Linear ? 0 : score_values);
  auto query_keys = arena.allocate_span<u8>(query.size() + lanes);
  auto reversed_target = arena.allocate_span<u8>(maximum_target + lanes);
  std::fill(query_keys.begin(), query_keys.end(), kernels::kQueryPadKey);
  for (usize index = 0; index < query.size(); ++index) {
    query_keys[index] = kernels::query_key(query[index]);
  }

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (target.empty()) {
      output[target_index] = {};
      continue;
    }
    std::fill(reversed_target.begin(), reversed_target.end(), kernels::kTargetPadKey);
    for (usize index = 0; index < target.size(); ++index) {
      reversed_target[index] = kernels::target_key(target[target.size() - 1 - index]);
    }
    std::fill(diagonal_minus_two.begin(), diagonal_minus_two.end(), ops.params.neg_inf);
    std::fill(diagonal_minus_one.begin(), diagonal_minus_one.end(), ops.params.neg_inf);
    std::fill(diagonal_current.begin(), diagonal_current.end(), ops.params.neg_inf);
    if constexpr (!Linear) {
      std::fill(target_gap_previous.begin(), target_gap_previous.end(), ops.params.neg_inf);
      std::fill(target_gap_current.begin(), target_gap_current.end(), ops.params.neg_inf);
      std::fill(query_gap_previous.begin(), query_gap_previous.end(), ops.params.neg_inf);
      std::fill(query_gap_current.begin(), query_gap_current.end(), ops.params.neg_inf);
    }

    diagonal_minus_two[0] = ops.params.origin;
    diagonal_minus_one[0] = ops.params.target_boundary(1);
    diagonal_minus_one[1] = ops.params.query_boundary(1);

    kernels::Endpoint<Score> anywhere{ops.params.origin, 0, 0};
    kernels::Endpoint<Score> query_edge{
        ops.params.query_boundary(query.size()), static_cast<u32>(query.size()), 0};
    kernels::Endpoint<Score> target_edge{
        ops.params.target_boundary(target.size()), 0, static_cast<u32>(target.size())};

    for (usize diagonal_index = 2; diagonal_index <= query.size() + target.size();
         ++diagonal_index) {
      if (diagonal_index <= target.size()) {
        diagonal_current[0] = ops.params.target_boundary(diagonal_index);
        if constexpr (!Linear) {
          target_gap_current[0] = ops.params.neg_inf;
          query_gap_current[0] = ops.params.neg_inf;
        }
      }
      const usize query_begin =
          std::max<usize>(1, diagonal_index > target.size() ? diagonal_index - target.size() : 1);
      const usize query_end = std::min(query.size(), diagonal_index - 1);
      auto diagonal_best = ops.neg_inf;
      // Full vectors and the padded tail share the same cell recurrence.
      const auto sweep = [&]<bool Padded>(usize query_position) HWY_ATTR {
        const usize reversed_begin = target.size() - (diagonal_index - query_position);
        const auto q = hn::LoadU(ops.d8, query_keys.data() + query_position - 1);
        const auto t = hn::LoadU(ops.d8, reversed_target.data() + reversed_begin);
        const auto substitution = Padded ? ops.padded_substitution(q, t) : ops.substitution(q, t);
        const auto diagonal =
            ops.add(hn::LoadU(ops.d, diagonal_minus_two.data() + query_position - 1), substitution);
        typename LaneOps<Score>::V target_gap;
        typename LaneOps<Score>::V query_gap;
        if constexpr (Linear) {
          target_gap =
              ops.add(hn::LoadU(ops.d, diagonal_minus_one.data() + query_position), ops.open);
          query_gap =
              ops.add(hn::LoadU(ops.d, diagonal_minus_one.data() + query_position - 1), ops.open);
        } else {
          target_gap = ops.gap(hn::LoadU(ops.d, diagonal_minus_one.data() + query_position),
                               hn::LoadU(ops.d, target_gap_previous.data() + query_position));
          query_gap = ops.gap(hn::LoadU(ops.d, diagonal_minus_one.data() + query_position - 1),
                              hn::LoadU(ops.d, query_gap_previous.data() + query_position - 1));
          hn::StoreU(target_gap, ops.d, target_gap_current.data() + query_position);
          hn::StoreU(query_gap, ops.d, query_gap_current.data() + query_position);
        }
        auto score = hn::Max(diagonal, hn::Max(query_gap, target_gap));
        if constexpr (Local && std::is_same_v<Score, i32>)
          score = hn::Max(score, ops.restart_floor);
        hn::StoreU(score, ops.d, diagonal_current.data() + query_position);
        if constexpr (Local)
          diagonal_best = hn::Max(diagonal_best, score);
      };
      usize query_position = query_begin;
      for (; query_position + lanes - 1 <= query_end; query_position += lanes)
        sweep.template operator()<false>(query_position);
      if (query_position <= query_end)
        sweep.template operator()<true>(query_position);
      if (diagonal_index <= query.size()) {
        diagonal_current[diagonal_index] = ops.params.query_boundary(diagonal_index);
        if constexpr (!Linear) {
          target_gap_current[diagonal_index] = ops.params.neg_inf;
          query_gap_current[diagonal_index] = ops.params.neg_inf;
        }
      }

      if constexpr (Local) {
        if (query_begin <= query_end) {
          const Score maximum = hn::ReduceMax(ops.d, diagonal_best);
          if (maximum >= anywhere.score) {
            const auto wanted = hn::Set(ops.d, maximum);
            usize found_query = std::numeric_limits<usize>::max();
            for (usize position = query_begin; position <= query_end; position += lanes) {
              const auto equal =
                  hn::Eq(hn::LoadU(ops.d, diagonal_current.data() + position), wanted);
              const intptr_t lane = hn::FindFirstTrue(ops.d, equal);
              if (lane >= 0) {
                found_query = position + static_cast<usize>(lane);
                break;
              }
            }
            const kernels::Endpoint<Score> candidate{
                maximum,
                static_cast<u32>(found_query),
                static_cast<u32>(diagonal_index - found_query)};
            if (kernels::better(candidate, anywhere)) {
              anywhere = candidate;
            }
          }
        }
      }
      if (track_query_edge && diagonal_index >= query.size() + 1) {
        const kernels::Endpoint<Score> candidate{diagonal_current[query.size()],
                                                 static_cast<u32>(query.size()),
                                                 static_cast<u32>(diagonal_index - query.size())};
        if (kernels::better(candidate, query_edge)) {
          query_edge = candidate;
        }
      }
      if (track_target_edge && diagonal_index >= target.size() + 1) {
        const usize query_position = diagonal_index - target.size();
        const kernels::Endpoint<Score> candidate{diagonal_current[query_position],
                                                 static_cast<u32>(query_position),
                                                 static_cast<u32>(target.size())};
        if (kernels::better(candidate, target_edge)) {
          target_edge = candidate;
        }
      }

      std::swap(diagonal_minus_two, diagonal_minus_one);
      std::swap(diagonal_minus_one, diagonal_current);
      std::swap(target_gap_previous, target_gap_current);
      std::swap(query_gap_previous, query_gap_current);
    }

    const kernels::Endpoint<Score> corner{diagonal_minus_one[query.size()],
                                          static_cast<u32>(query.size()),
                                          static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(ops.params, anywhere, query_edge, target_edge, corner);
  }
}

template <typename Score>
void antidiagonal_kernel(SequenceView query,
                         std::span<const SequenceView> targets,
                         const ScoreScheme &scoring,
                         std::span<AlignmentScore> output,
                         AlignmentMode mode,
                         Arena &arena) {
  const auto run = [&]<bool Local, bool Linear>() {
    antidiagonal_dp<Score, Local, Linear>(query, targets, scoring, output, mode, arena);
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
void antidiagonal_width(SequenceView query,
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
  HWY_EXPORT_T(AntidiagonalDispatch, antidiagonal_kernel<Score>);
  HWY_DYNAMIC_DISPATCH_T(AntidiagonalDispatch)(query, targets, scoring, output, mode, arena);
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
