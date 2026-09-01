#include "score.h"

namespace actoralign {

i8 ScoreScheme::score(Base a, Base b) const noexcept {
  return bases_compatible(a, b) ? match_ : mismatch_;
}

ScoreScheme::ScoreScheme(i8 match_score, i8 mismatch_score, i8 open_score, i8 extend_score) noexcept
    : match_(match_score),
      mismatch_(mismatch_score),
      gap_open_(open_score),
      gap_extend_(extend_score) {}

std::expected<ScoreScheme, ScoreError> ScoreScheme::make(i8 match,
                                                         i8 mismatch,
                                                         i8 gap_open,
                                                         i8 gap_extend) {
  if (gap_open > 0) {
    return std::unexpected(ScoreError::PositiveGapOpen);
  }
  if (gap_extend > 0) {
    return std::unexpected(ScoreError::PositiveGapExtend);
  }
  return ScoreScheme(match, mismatch, gap_open, gap_extend);
}

std::expected<ScoreScheme, ScoreError> ScoreScheme::simple_linear(i8 match, i8 mismatch, i8 gap) {
  return make(match, mismatch, gap, gap);
}

} // namespace actoralign
