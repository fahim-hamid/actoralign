#pragma once

#include <span>

#include "align.h"

namespace actoralign {

template <typename Score, Gaps gaps>
[[nodiscard]] usize scalar_size(Sequence target) noexcept;

template <typename Score, Gaps gaps>
[[nodiscard]] i32 scalar(Sequence query, Sequence target,
                         const ScoreScheme &scoring, std::span<Score> workspace,
                         AlignFlags flags);

} // namespace actoralign
