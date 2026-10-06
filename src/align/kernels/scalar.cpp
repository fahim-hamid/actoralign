#include <algorithm>

#include "align/internal.h"

namespace actoralign {

template <bool Local, bool Linear>
static void scalar_dp(SequenceView query,
                      std::span<const SequenceView> targets,
                      const ScoreScheme &scoring,
                      AlignmentMode mode,
                      Arena &arena,
                      std::span<AlignmentScore> output) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  const ArenaFrame frame(arena);
  usize maximum_target = 0;
  for (const SequenceView target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  auto previous_storage = arena.allocate_span<i64>(maximum_target + 1);
  auto current_storage = arena.allocate_span<i64>(maximum_target + 1);
  auto vertical = arena.allocate_span<i64>(Linear ? 0 : maximum_target + 1);
  const auto params = kernels::make_params<i64>(scoring, Local ? AlignmentMode::Local : mode);
  const bool track_query_edge = !Local && (mode == AlignmentMode::SemiGlobalQueryFixed ||
                                           mode == AlignmentMode::SemiGlobalOverlap);
  const bool track_target_edge = !Local && (mode == AlignmentMode::SemiGlobalTargetFixed ||
                                            mode == AlignmentMode::SemiGlobalOverlap);

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const SequenceView target = targets[target_index];
    if (target.empty()) {
      output[target_index] = {};
      continue;
    }
    auto previous = previous_storage.first(target.size() + 1);
    auto current = current_storage.first(target.size() + 1);

    for (usize column = 0; column <= target.size(); ++column) {
      previous[column] = params.target_boundary(column);
      if constexpr (!Linear)
        vertical[column] = params.neg_inf;
    }

    kernels::Endpoint<i64> anywhere{params.origin, 0, 0};
    kernels::Endpoint<i64> target_edge{previous.back(), 0, static_cast<u32>(target.size())};

    for (usize query_position = 1; query_position <= query.size(); ++query_position) {
      i64 northwest = previous[0];
      i64 west = params.query_boundary(query_position);
      i64 horizontal = params.neg_inf;
      current[0] = west;

      for (usize target_position = 1; target_position <= target.size(); ++target_position) {
        const i64 north = previous[target_position];
        const i64 substitution =
            bases_compatible(query[query_position - 1], target[target_position - 1])
                ? params.match
                : params.mismatch;
        const i64 diagonal = northwest + substitution;
        i64 up;
        if constexpr (Linear) {
          up = north + params.open;
          horizontal = west + params.open;
        } else {
          up = std::max(north + params.open, vertical[target_position] + params.extend);
          vertical[target_position] = up;
          horizontal = std::max(west + params.open, horizontal + params.extend);
        }
        i64 score = std::max({diagonal, up, horizontal});
        if constexpr (Local) {
          score = std::max<i64>(score, 0);
        }
        current[target_position] = score;

        if constexpr (Local) {
          // Row-major traversal already visits tied endpoints in preference order.
          if (score > anywhere.score)
            anywhere = {score, static_cast<u32>(query_position), static_cast<u32>(target_position)};
        }
        northwest = north;
        west = score;
      }

      if (track_target_edge) {
        const kernels::Endpoint<i64> edge{
            current.back(), static_cast<u32>(query_position), static_cast<u32>(target.size())};
        if (kernels::better(edge, target_edge)) {
          target_edge = edge;
        }
      }
      std::swap(previous, current);
    }

    kernels::Endpoint<i64> query_edge{previous[0], static_cast<u32>(query.size()), 0};
    if (track_query_edge) {
      for (usize target_position = 1; target_position <= target.size(); ++target_position) {
        const kernels::Endpoint<i64> candidate{previous[target_position],
                                               static_cast<u32>(query.size()),
                                               static_cast<u32>(target_position)};
        if (kernels::better(candidate, query_edge)) {
          query_edge = candidate;
        }
      }
    }
    const kernels::Endpoint<i64> corner{
        previous.back(), static_cast<u32>(query.size()), static_cast<u32>(target.size())};
    output[target_index] = kernels::finish(params, anywhere, query_edge, target_edge, corner);
  }
}

void scalar(SequenceView query,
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
  const auto run = [&]<bool Local, bool Linear>() {
    scalar_dp<Local, Linear>(query, targets, scoring, mode, arena, output);
  };
  const bool linear = scoring.gap_open == scoring.gap_extend;
  if (mode == AlignmentMode::Local) {
    linear ? run.template operator()<true, true>() : run.template operator()<true, false>();
  } else {
    linear ? run.template operator()<false, true>() : run.template operator()<false, false>();
  }
}

} // namespace actoralign
