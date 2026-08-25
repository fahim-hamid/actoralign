#pragma once

#include <expected>

#include "base.h"

namespace actoralign {

// SIMD kernels are intentionally unchecked. i16 inputs must keep required-
// begin DP state in signed i16, local/restart scores in 0..65535, and sequence
// coordinates in u16. i32 inputs may contain at most 2,000,000 bases per
// sequence; with i8 scoring values this bounds every DP state inside i32.
enum class ScoreError { PositiveGapOpen, PositiveGapExtend };

class ScoreScheme {
public:
  [[nodiscard]] static std::expected<ScoreScheme, ScoreError>
  make(i8 match, i8 mismatch, i8 gap_open, i8 gap_extend);

  // Returns the score of base a against base b
  [[nodiscard]] i8 score(Base a, Base b) const noexcept;

  [[nodiscard]] i8 match() const noexcept { return match_; }
  [[nodiscard]] i8 mismatch() const noexcept { return mismatch_; }
  [[nodiscard]] i8 gap_open() const noexcept { return gap_open_; }
  [[nodiscard]] i8 gap_extend() const noexcept { return gap_extend_; }

  // Generate uniform match/mismatch scoring with open == extend.
  [[nodiscard]] static std::expected<ScoreScheme, ScoreError>
  simple_linear(i8 match, i8 mismatch, i8 gap);

private:
  ScoreScheme(i8 match, i8 mismatch, i8 gap_open, i8 gap_extend) noexcept;

  i8 match_;
  i8 mismatch_;
  i8 gap_open_;
  i8 gap_extend_;
};

} // namespace actoralign
