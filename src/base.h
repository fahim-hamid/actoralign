#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <print>
#include <span>

namespace actoralign {

using u8 = std::uint8_t;
using u16 = std::uint16_t;
using u32 = std::uint32_t;
using u64 = std::uint64_t;
using usize = std::size_t;

using i8 = std::int8_t;
using i16 = std::int16_t;
using i32 = std::int32_t;
using i64 = std::int64_t;
using isize = std::ptrdiff_t;

inline usize checked_add(usize lhs, usize rhs) {
  if (lhs > std::numeric_limits<usize>::max() - rhs) {
    std::print(stderr, "usize addition overflow: {} + {}\n", lhs, rhs);
    std::abort();
  }

  return lhs + rhs;
}

inline usize checked_mul(usize lhs, usize rhs) {
  if (lhs != 0 && rhs > std::numeric_limits<usize>::max() / lhs) {
    std::print(stderr, "usize multiplication overflow: {} * {}\n", lhs, rhs);
    std::abort();
  }

  return lhs * rhs;
}

struct Base {
  u8 val;
};
static_assert(sizeof(Base) == sizeof(u8));

using Sequence = std::span<const Base>;
struct SequencePair {
  Sequence query, target;
};

enum class Alphabet { Dna4 };

} // namespace actoralign
