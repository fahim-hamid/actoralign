#pragma once

#include <span>

#include "align.h"

namespace actoralign {

template <typename Score, Gaps gaps>
[[nodiscard]] usize scan_size(Sequence query, std::span<const Sequence> targets,
                              const ScoreScheme &scoring);

template <typename Score, Gaps gaps>
void scan(Sequence query, std::span<const Sequence> targets,
          const ScoreScheme &scoring, std::span<Score> workspace,
          std::span<i32> output_scores, AlignFlags flags);

} // namespace actoralign
