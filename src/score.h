#pragma once

#include <expected>

#include "base.h"

namespace actoralign {

enum class ScoreError {
  PositiveGapOpen,
  PositiveGapExtend,
};

class ScoreScheme {
public:
  [[nodiscard]] static std::expected<ScoreScheme, ScoreError> make(i8 match,
                                                                   i8 mismatch,
                                                                   i8 gap_open,
                                                                   i8 gap_extend);

  [[nodiscard]] i8 score(Base a, Base b) const noexcept;

  [[nodiscard]] i8 match() const noexcept {
    return match_;
  }
  [[nodiscard]] i8 mismatch() const noexcept {
    return mismatch_;
  }
  [[nodiscard]] i8 gap_open() const noexcept {
    return gap_open_;
  }
  [[nodiscard]] i8 gap_extend() const noexcept {
    return gap_extend_;
  }

  [[nodiscard]] static std::expected<ScoreScheme, ScoreError> simple_linear(i8 match,
                                                                            i8 mismatch,
                                                                            i8 gap);

private:
  ScoreScheme(i8 match, i8 mismatch, i8 gap_open, i8 gap_extend) noexcept;

  i8 match_;
  i8 mismatch_;
  i8 gap_open_;
  i8 gap_extend_;
};

} // namespace actoralign
