#include "kernels/scalar.h"

#include <algorithm>
#include <cstddef>
#include <limits>

namespace actoralign {
namespace {

template <typename Score, Gaps gaps>
[[nodiscard]] i32 scalar_kernel(Sequence query, Sequence target,
                                const ScoreScheme &scoring,
                                std::span<Score> workspace, AlignFlags flags) {
  constexpr bool Affine = gaps == Gaps::Affine;
  constexpr AlignFlags begin_mask =
      AlignFlags::RequireQueryBegin | AlignFlags::RequireTargetBegin;
  constexpr AlignFlags end_mask =
      AlignFlags::RequireQueryEnd | AlignFlags::RequireTargetEnd;
  const AlignFlags begin = flags & begin_mask;
  const AlignFlags end = flags & end_mask;
  const Score gap_open = static_cast<Score>(scoring.gap_open);
  const Score gap_extend = static_cast<Score>(scoring.gap_extend);
  const Score origin = begin == AlignFlags::Local
                           ? std::numeric_limits<Score>::lowest()
                           : Score{0};
  constexpr i64 minimum = std::numeric_limits<Score>::lowest();
  constexpr i64 maximum = std::numeric_limits<Score>::max();
  const usize columns = target.size() + 1;
  auto previous = workspace.first(columns);
  auto current = workspace.subspan(columns, columns);
  std::span<Score> vertical;
  if constexpr (Affine) {
    vertical = workspace.subspan(2 * columns, columns);
  }

  previous[0] = origin;
  for (usize column = 1; column < columns; ++column) {
    if (begin == AlignFlags::Local) {
      previous[column] = origin;
    } else if (!has_flag(flags, AlignFlags::RequireTargetBegin)) {
      previous[column] = Score{0};
    } else if constexpr (Affine) {
      previous[column] =
          static_cast<Score>(static_cast<i64>(gap_open) +
                             static_cast<i64>(column - 1) * gap_extend);
    } else {
      previous[column] =
          static_cast<Score>(static_cast<i64>(column) * gap_open);
    }
  }
  if constexpr (Affine) {
    std::fill(vertical.begin(), vertical.end(),
              std::numeric_limits<Score>::lowest());
  }

  Score best = origin;
  Score right = previous.back();
  for (usize query_position = 1; query_position <= query.size();
       ++query_position) {
    Score northwest = previous[0];
    Score west;
    if (begin == AlignFlags::Local) {
      west = origin;
    } else if (!has_flag(flags, AlignFlags::RequireQueryBegin)) {
      west = Score{0};
    } else if constexpr (Affine) {
      west =
          static_cast<Score>(static_cast<i64>(gap_open) +
                             static_cast<i64>(query_position - 1) * gap_extend);
    } else {
      west = static_cast<Score>(static_cast<i64>(query_position) * gap_open);
    }
    current[0] = west;
    Score horizontal = std::numeric_limits<Score>::lowest();
    const Score *__restrict north_row = previous.data();
    Score *__restrict output_row = current.data();
    Score *__restrict vertical_row =
        Affine ? vertical.data() : static_cast<Score *>(nullptr);
    const Base *__restrict target_symbols = target.data();
    const i8 *__restrict substitutions =
        scoring.matrix.data() +
        static_cast<usize>(query[query_position - 1].val) *
            scoring.alphabet_size;

    for (usize target_position = 1; target_position < columns;
         ++target_position) {
      const Score north = north_row[target_position];
      const i64 diagonal =
          static_cast<i64>(northwest) +
          substitutions[target_symbols[target_position - 1].val];
      i64 value;

      if constexpr (Affine) {
        const i64 deletion = std::max(
            static_cast<i64>(north) + gap_open,
            static_cast<i64>(vertical_row[target_position]) + gap_extend);
        vertical_row[target_position] =
            static_cast<Score>(std::clamp(deletion, minimum, maximum));

        const i64 insertion =
            std::max(static_cast<i64>(west) + gap_open,
                     static_cast<i64>(horizontal) + gap_extend);
        horizontal =
            static_cast<Score>(std::clamp(insertion, minimum, maximum));

        value =
            std::max({diagonal, static_cast<i64>(vertical_row[target_position]),
                      static_cast<i64>(horizontal)});
      } else {
        value = std::max({diagonal, static_cast<i64>(north) + gap_open,
                          static_cast<i64>(west) + gap_open});
      }

      const Score score =
          static_cast<Score>(std::clamp(value, minimum, maximum));
      if (end == AlignFlags::Local) {
        best = std::max(best, score);
      }

      output_row[target_position] = score;
      northwest = north;
      west = score;
    }

    if (end == AlignFlags::RequireTargetEnd) {
      right = std::max(right, current.back());
    }
    std::swap(previous, current);
  }

  Score physical;
  if (end == AlignFlags::Local) {
    physical = best;
  } else if (end == end_mask) {
    physical = previous.back();
  } else if (end == AlignFlags::RequireQueryEnd) {
    physical = *std::max_element(previous.begin(), previous.end());
  } else {
    physical = right;
  }
  return static_cast<i32>(static_cast<i64>(physical) -
                          static_cast<i64>(origin));
}

} // namespace

template <typename Score, Gaps gaps>
usize scalar_size(Sequence target) noexcept {
  return (target.size() + 1) * (gaps == Gaps::Affine ? 3 : 2);
}

template <typename Score, Gaps gaps>
i32 scalar(Sequence query, Sequence target, const ScoreScheme &scoring,
           std::span<Score> workspace, AlignFlags flags) {
  return scalar_kernel<Score, gaps>(query, target, scoring, workspace, flags);
}

template usize scalar_size<i16, Gaps::Linear>(Sequence) noexcept;
template usize scalar_size<i16, Gaps::Affine>(Sequence) noexcept;
template usize scalar_size<i32, Gaps::Linear>(Sequence) noexcept;
template usize scalar_size<i32, Gaps::Affine>(Sequence) noexcept;

template i32 scalar<i16, Gaps::Linear>(Sequence, Sequence, const ScoreScheme &,
                                       std::span<i16>, AlignFlags);
template i32 scalar<i16, Gaps::Affine>(Sequence, Sequence, const ScoreScheme &,
                                       std::span<i16>, AlignFlags);
template i32 scalar<i32, Gaps::Linear>(Sequence, Sequence, const ScoreScheme &,
                                       std::span<i32>, AlignFlags);
template i32 scalar<i32, Gaps::Affine>(Sequence, Sequence, const ScoreScheme &,
                                       std::span<i32>, AlignFlags);

} // namespace actoralign
