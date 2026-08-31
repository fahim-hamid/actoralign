#pragma once

#include <span>

#include "align.h"

namespace actoralign {

void scalar(SequenceView query,
            std::span<const SequenceView> targets,
            const ScoreScheme &scoring,
            AlignmentMode mode,
            Arena &arena,
            std::span<AlignmentScore> output);

template <typename Score>
void striped(SequenceView query,
             std::span<const SequenceView> targets,
             const ScoreScheme &scoring,
             AlignmentMode mode,
             Arena &arena,
             std::span<AlignmentScore> output);

template <typename Score>
void scan(SequenceView query,
          std::span<const SequenceView> targets,
          const ScoreScheme &scoring,
          AlignmentMode mode,
          Arena &arena,
          std::span<AlignmentScore> output);

template <typename Score>
void antidiagonal(SequenceView query,
                  std::span<const SequenceView> targets,
                  const ScoreScheme &scoring,
                  AlignmentMode mode,
                  Arena &arena,
                  std::span<AlignmentScore> output);

template <typename Score>
void interseq(SequenceView query,
              std::span<const SequenceView> targets,
              const ScoreScheme &scoring,
              AlignmentMode mode,
              Arena &arena,
              std::span<AlignmentScore> output);

} // namespace actoralign
