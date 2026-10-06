#include <algorithm>
#include <array>
#include <limits>
#include <type_traits>

#include "align/internal.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/kernels/striped.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

template <typename Score, bool Local, bool Linear>
HWY_NOINLINE void striped_dp(SequenceView query,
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
  const usize segments = (query.size() + lanes - 1) / lanes;
  const usize values = segments * lanes;
  const usize bottom_index = query.size() - 1;
  const usize bottom_offset = (bottom_index % segments) * lanes + bottom_index / segments;

  u16 used_symbols = 0;
  for (const SequenceView target : targets) {
    for (const Base base : target) {
      used_symbols |= static_cast<u16>(u16{1} << base.value);
    }
  }
  std::array<u8, 16> profile_rows{};
  usize profile_count = 0;
  for (u8 symbol = 0; symbol < 15; ++symbol) {
    if ((used_symbols & static_cast<u16>(u16{1} << symbol)) != 0) {
      profile_rows[symbol] = static_cast<u8>(profile_count++);
    }
  }

  auto profile = arena.allocate_span<Score>(profile_count * values);
  auto previous = arena.allocate_span<Score>(values);
  auto current = arena.allocate_span<Score>(values);
  auto gap_state = arena.allocate_span<Score>(Linear ? 0 : values);

  std::fill(profile.begin(), profile.end(), ops.params.pad_score);
  for (u8 symbol = 0; symbol < 15; ++symbol) {
    if ((used_symbols & static_cast<u16>(u16{1} << symbol)) == 0) {
      continue;
    }
    for (usize query_index = 0; query_index < query.size(); ++query_index) {
      const usize segment = query_index % segments;
      const usize lane = query_index / segments;
      profile[static_cast<usize>(profile_rows[symbol]) * values + segment * lanes + lane] =
          bases_compatible(query[query_index], Base{static_cast<u8>(symbol)}) ? ops.params.match
                                                                              : ops.params.mismatch;
    }
  }

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (target.empty()) {
      output[target_index] = {};
      continue;
    }
    std::fill(current.begin(), current.end(), ops.params.neg_inf);
    for (usize query_index = 0; query_index < query.size(); ++query_index) {
      current[(query_index % segments) * lanes + query_index / segments] =
          ops.params.query_boundary(query_index + 1);
    }
    std::fill(gap_state.begin(), gap_state.end(), ops.params.neg_inf);

    kernels::Endpoint<Score> anywhere{ops.params.origin, 0, 0};
    kernels::Endpoint<Score> query_edge{current[bottom_offset], static_cast<u32>(query.size()), 0};

    for (usize target_position = 1; target_position <= target.size(); ++target_position) {
      std::swap(previous, current);
      const Score *const substitutions =
          profile.data() + profile_rows[target[target_position - 1].value] * values;
      auto diagonal =
          hn::Slide1Up(ops.d, hn::LoadU(ops.d, previous.data() + (segments - 1) * lanes));
      diagonal = hn::InsertLane(diagonal, 0, ops.params.target_boundary(target_position - 1));
      const Score top = ops.params.target_boundary(target_position);
      auto insertion = hn::InsertLane(
          ops.neg_inf,
          0,
          static_cast<Score>(std::max<i64>(std::numeric_limits<Score>::lowest(),
                                           static_cast<i64>(top) + ops.params.open)));
      auto column_best = ops.neg_inf;

      HWY_UNROLL(8)
      for (usize segment = 0; segment < segments; ++segment) {
        const usize offset = segment * lanes;
        const auto north = hn::LoadU(ops.d, previous.data() + offset);
        const auto diagonal_score = ops.add(diagonal, hn::LoadU(ops.d, substitutions + offset));
        typename LaneOps<Score>::V deletion;
        if constexpr (Linear) {
          deletion = ops.add(north, ops.open);
        } else {
          deletion = ops.gap(north, hn::LoadU(ops.d, gap_state.data() + offset));
          hn::StoreU(deletion, ops.d, gap_state.data() + offset);
        }
        auto score = hn::Max(diagonal_score, hn::Max(deletion, insertion));
        if constexpr (Local && std::is_same_v<Score, i32>)
          score = hn::Max(score, ops.restart_floor);
        hn::StoreU(score, ops.d, current.data() + offset);
        if constexpr (Local)
          column_best = hn::Max(column_best, score);
        if constexpr (Linear)
          insertion = ops.add(score, ops.open);
        else
          insertion = ops.gap(score, insertion);
        diagonal = north;
      }

      // Lazy-F correction carries gaps across stripe boundaries.
      for (usize pass = 1; pass < lanes; ++pass) {
        insertion = hn::Slide1Up(ops.d, insertion);
        insertion = hn::InsertLane(insertion, 0, ops.params.neg_inf);
        bool propagate = true;
        for (usize segment = 0; propagate && segment < segments; ++segment) {
          Score *const address = current.data() + segment * lanes;
          const auto stored = hn::LoadU(ops.d, address);
          auto score = stored;
          const auto improved = hn::Gt(insertion, stored);
          if (!hn::AllFalse(ops.d, improved)) {
            score = hn::IfThenElse(improved, insertion, stored);
            hn::StoreU(score, ops.d, address);
            if constexpr (Local)
              column_best = hn::Max(column_best, score);
          }
          const auto extended = ops.add(insertion, ops.extend);
          const auto opened = ops.add(score, ops.open);
          insertion = ops.params.open <= ops.params.extend ? extended : hn::Max(extended, opened);
          propagate = !hn::AllFalse(ops.d, hn::Or(hn::Gt(extended, opened), improved));
        }
        if (!propagate) {
          break;
        }
      }

      if constexpr (Local) {
        const Score maximum = hn::ReduceMax(ops.d, column_best);
        if (maximum >= anywhere.score) {
          const auto wanted = hn::Set(ops.d, maximum);
          usize query_end = std::numeric_limits<usize>::max();
          for (usize segment = 0; segment < segments; ++segment) {
            const auto equal = hn::Eq(hn::LoadU(ops.d, current.data() + segment * lanes), wanted);
            const intptr_t lane = hn::FindFirstTrue(ops.d, equal);
            if (lane >= 0)
              query_end = std::min(query_end, static_cast<usize>(lane) * segments + segment + 1);
          }
          const kernels::Endpoint<Score> candidate{
              maximum, static_cast<u32>(query_end), static_cast<u32>(target_position)};
          if (kernels::better(candidate, anywhere)) {
            anywhere = candidate;
          }
        }
      }

      if (track_query_edge) {
        const kernels::Endpoint<Score> bottom{current[bottom_offset],
                                              static_cast<u32>(query.size()),
                                              static_cast<u32>(target_position)};
        if (kernels::better(bottom, query_edge)) {
          query_edge = bottom;
        }
      }
    }

    kernels::Endpoint<Score> target_edge{
        ops.params.target_boundary(target.size()), 0, static_cast<u32>(target.size())};
    if (track_target_edge) {
      for (usize segment = 0; segment < segments; ++segment) {
        for (usize lane = 0; lane < lanes; ++lane) {
          const usize query_end = lane * segments + segment + 1;
          const kernels::Endpoint<Score> candidate{current[segment * lanes + lane],
                                                   static_cast<u32>(query_end),
                                                   static_cast<u32>(target.size())};
          if (kernels::better(candidate, target_edge)) {
            target_edge = candidate;
          }
        }
      }
    }
    const kernels::Endpoint<Score> corner{
        current[bottom_offset], static_cast<u32>(query.size()), static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(ops.params, anywhere, query_edge, target_edge, corner);
  }
}

template <typename Score>
void striped_kernel(SequenceView query,
                    std::span<const SequenceView> targets,
                    const ScoreScheme &scoring,
                    std::span<AlignmentScore> output,
                    AlignmentMode mode,
                    Arena &arena) {
  const auto run = [&]<bool Local, bool Linear>() {
    striped_dp<Score, Local, Linear>(query, targets, scoring, output, mode, arena);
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
void striped_width(SequenceView query,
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
  HWY_EXPORT_T(StripedDispatch, striped_kernel<Score>);
  HWY_DYNAMIC_DISPATCH_T(StripedDispatch)(query, targets, scoring, output, mode, arena);
}

void striped_i16(SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output) {
  striped_width<i16>(query, targets, scoring, mode, arena, output);
}

void striped_i32(SequenceView query,
                 std::span<const SequenceView> targets,
                 const ScoreScheme &scoring,
                 AlignmentMode mode,
                 Arena &arena,
                 std::span<AlignmentScore> output) {
  striped_width<i32>(query, targets, scoring, mode, arena, output);
}

} // namespace actoralign
#endif
