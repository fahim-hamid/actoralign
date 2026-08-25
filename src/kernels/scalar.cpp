#include "kernels.h"

#include <algorithm>
#include <cassert>

#include "kernels/common.h"

namespace actoralign {

void scalar(Sequence query, std::span<const Sequence> targets,
            const ScoreScheme &scoring, std::span<AlignmentScore> output,
            AlignmentMode mode, Arena &arena) {
  assert(output.size() >= targets.size());
  const ArenaFrame frame(arena);
  usize maximum_target = 0;
  for (const Sequence target : targets) {
    maximum_target = std::max(maximum_target, target.size());
  }
  auto previous_storage = arena.allocate_span<i64>(maximum_target + 1);
  auto current_storage = arena.allocate_span<i64>(maximum_target + 1);
  auto vertical_storage = arena.allocate_span<i64>(maximum_target + 1);
  const auto params = kernels::make_params<i64>(scoring, mode);

  for (usize target_index = 0; target_index < targets.size(); ++target_index) {
    const Sequence target = targets[target_index];
    auto previous = previous_storage.first(target.size() + 1);
    auto current = current_storage.first(target.size() + 1);
    auto vertical = vertical_storage.first(target.size() + 1);

    for (usize column = 0; column <= target.size(); ++column) {
      previous[column] = params.target_boundary(column);
      vertical[column] = params.neg_inf;
    }

    kernels::Candidate<i64> anywhere{params.origin, 0, 0};
    kernels::Candidate<i64> target_edge{previous.back(), 0,
                                        static_cast<u32>(target.size())};

    for (usize query_position = 1; query_position <= query.size();
         ++query_position) {
      i64 northwest = previous[0];
      i64 west = params.query_boundary(query_position);
      i64 horizontal = params.neg_inf;
      current[0] = west;

      for (usize target_position = 1; target_position <= target.size();
           ++target_position) {
        const i64 north = previous[target_position];
        const i64 diagonal =
            northwest + scoring.score(query[query_position - 1],
                                      target[target_position - 1]);
        vertical[target_position] = std::max(
            north + params.open, vertical[target_position] + params.extend);
        horizontal = std::max(west + params.open, horizontal + params.extend);
        i64 score = std::max({diagonal, vertical[target_position], horizontal});
        if (params.restart()) {
          score = std::max<i64>(score, 0);
        }
        current[target_position] = score;

        const kernels::Candidate<i64> candidate{
            score, static_cast<u32>(query_position),
            static_cast<u32>(target_position)};
        if (kernels::better(candidate, anywhere)) {
          anywhere = candidate;
        }
        northwest = north;
        west = score;
      }

      const kernels::Candidate<i64> edge{current.back(),
                                         static_cast<u32>(query_position),
                                         static_cast<u32>(target.size())};
      if (kernels::better(edge, target_edge)) {
        target_edge = edge;
      }
      std::swap(previous, current);
    }

    kernels::Candidate<i64> query_edge{previous[0],
                                       static_cast<u32>(query.size()), 0};
    for (usize target_position = 1; target_position <= target.size();
         ++target_position) {
      const kernels::Candidate<i64> candidate{
          previous[target_position], static_cast<u32>(query.size()),
          static_cast<u32>(target_position)};
      if (kernels::better(candidate, query_edge)) {
        query_edge = candidate;
      }
    }
    const kernels::Candidate<i64> corner{previous.back(),
                                         static_cast<u32>(query.size()),
                                         static_cast<u32>(target.size())};
    output[target_index] =
        kernels::finish(params, anywhere, query_edge, target_edge, corner);
  }
}

} // namespace actoralign
