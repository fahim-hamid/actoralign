#include "score.h"

#include <utility>

namespace actoralign {

i8 ScoreScheme::score(Base a, Base b) const {
  return matrix[static_cast<usize>(a.val) * alphabet_size + b.val];
}

ScoreScheme ScoreScheme::simple_linear(i8 match, i8 mismatch, i8 gap) {
  constexpr u8 alphabet_size = 4;
  std::vector<i8> matrix(alphabet_size * alphabet_size, mismatch);

  for (usize base = 0; base < alphabet_size; ++base) {
    matrix[base * alphabet_size + base] = match;
  }

  return {
      .matrix = std::move(matrix),
      .alphabet_size = alphabet_size,
      .gap_open = gap,
      .gap_extend = 0,
  };
}

} // namespace actoralign
