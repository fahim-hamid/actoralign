#pragma once

#include <span>

#include "align.h"

namespace actoralign {

template <typename Score, Gaps gaps>
[[nodiscard]] usize striped_size(Sequence query, const ScoreScheme &scoring);

template <typename Score, Gaps gaps>
void striped(Sequence query, std::span<const Sequence> targets,
             const ScoreScheme &scoring, std::span<Score> workspace,
             std::span<i32> output_scores, AlignFlags flags);

} // namespace actoralign
