#pragma once

#include <span>

#include "align.h"

namespace actoralign {

// Targets are packed position-major. The lane stride is target_lengths.size(),
// and the target extent is targets.size() / target_lengths.size().
template <typename Score, Gaps gaps>
[[nodiscard]] usize interseq_size(std::span<const Base> targets,
                                  std::span<const u32> target_lengths) noexcept;

template <typename Score, Gaps gaps>
void interseq(Sequence query, std::span<const Base> targets,
              std::span<const u32> target_lengths, const ScoreScheme &scoring,
              std::span<Score> workspace, std::span<i32> output_scores,
              AlignFlags flags);

} // namespace actoralign
