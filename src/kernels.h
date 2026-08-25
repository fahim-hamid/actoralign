#pragma once

#include <span>

#include "align.h"

namespace actoralign {

void scalar(Sequence query, std::span<const Sequence> targets,
            const ScoreScheme &scoring, std::span<AlignmentScore> output,
            AlignmentMode mode, Arena &arena);

template <typename Score>
void striped(Sequence query, std::span<const Sequence> targets,
             const ScoreScheme &scoring, std::span<AlignmentScore> output,
             AlignmentMode mode, Arena &arena);

template <typename Score>
void scan(Sequence query, std::span<const Sequence> targets,
          const ScoreScheme &scoring, std::span<AlignmentScore> output,
          AlignmentMode mode, Arena &arena);

template <typename Score>
void antidiagonal(Sequence query, std::span<const Sequence> targets,
                  const ScoreScheme &scoring, std::span<AlignmentScore> output,
                  AlignmentMode mode, Arena &arena);

template <typename Score>
void interseq(Sequence query, std::span<const Sequence> targets,
              const ScoreScheme &scoring, std::span<AlignmentScore> output,
              AlignmentMode mode, Arena &arena);

} // namespace actoralign
