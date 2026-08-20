#pragma once

#include <vector>

#include "base.h"

namespace actoralign {

struct ScoreScheme {
  // Row-major alphabet_size x alphabet_size substitution scores.
  std::vector<i8> matrix;

  u8 alphabet_size;
  i8 gap_open;
  i8 gap_extend;

  // Returns the score of base a against base b
  i8 score(Base a, Base b) const;

  // Generate a DNA matrix from uniform match/mismatch scores.
  static ScoreScheme simple_linear(i8 match, i8 mismatch, i8 gap);
};

} // namespace actoralign
