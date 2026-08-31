#pragma once

#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <limits>
#include <print>
#include <span>
#include <string_view>
#include <utility>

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

#ifdef NDEBUG
inline constexpr bool kAssertionsEnabled = false;
#else
inline constexpr bool kAssertionsEnabled = true;
#endif

namespace detail {

[[noreturn]] inline void fail(const char *file,
                              int line,
                              std::string_view kind,
                              std::string_view condition) noexcept {
  std::print(stderr, "{}:{}: {} failed: {}\n", file, line, kind, condition);
  std::abort();
}

template <typename... Args>
[[noreturn]] inline void fail(const char *file,
                              int line,
                              std::string_view kind,
                              std::string_view condition,
                              std::format_string<Args...> format,
                              Args &&...args) noexcept {
  std::print(stderr, "{}:{}: {} failed: {}: ", file, line, kind, condition);
  std::print(stderr, format, std::forward<Args>(args)...);
  std::fputc('\n', stderr);
  std::abort();
}

} // namespace detail

} // namespace actoralign

#define AA_ASSERT(condition, ...)                                                                  \
  do {                                                                                             \
    if constexpr (::actoralign::kAssertionsEnabled) {                                              \
      if (!(condition)) {                                                                          \
        ::actoralign::detail::fail(                                                                \
            __FILE__, __LINE__, "assertion", #condition __VA_OPT__(, ) __VA_ARGS__);               \
      }                                                                                            \
    }                                                                                              \
  } while (false)

#define AA_CHECK(condition, ...)                                                                   \
  do {                                                                                             \
    if (!(condition)) {                                                                            \
      ::actoralign::detail::fail(                                                                  \
          __FILE__, __LINE__, "check", #condition __VA_OPT__(, ) __VA_ARGS__);                     \
    }                                                                                              \
  } while (false)

#define AA_PANIC(...)                                                                              \
  ::actoralign::detail::fail(                                                                      \
      __FILE__, __LINE__, "panic", "unconditional" __VA_OPT__(, ) __VA_ARGS__)

#define AA_UNREACHABLE(...)                                                                        \
  ::actoralign::detail::fail(                                                                      \
      __FILE__, __LINE__, "unreachable", "control flow" __VA_OPT__(, ) __VA_ARGS__)

namespace actoralign {

[[nodiscard]] constexpr usize checked_add(usize lhs, usize rhs) {
  AA_CHECK(
      lhs <= std::numeric_limits<usize>::max() - rhs, "usize addition overflow: {} + {}", lhs, rhs);

  return lhs + rhs;
}

[[nodiscard]] constexpr usize checked_mul(usize lhs, usize rhs) {
  AA_CHECK(lhs == 0 || rhs <= std::numeric_limits<usize>::max() / lhs,
           "usize multiplication overflow: {} * {}",
           lhs,
           rhs);

  return lhs * rhs;
}

[[nodiscard]] constexpr usize ceil_div(usize numerator, usize denominator) {
  AA_CHECK(denominator != 0, "division by zero");
  return numerator / denominator + static_cast<usize>(numerator % denominator != 0);
}

[[nodiscard]] constexpr usize align_up(usize value, usize alignment) {
  AA_CHECK(alignment != 0, "zero alignment");
  return checked_mul(ceil_div(value, alignment), alignment);
}

template <std::integral To, std::integral From>
[[nodiscard]] constexpr To checked_cast(From value) {
  AA_CHECK(std::in_range<To>(value), "integer does not fit destination type");
  return static_cast<To>(value);
}

static_assert(checked_add(2, 3) == 5);
static_assert(checked_mul(4, 5) == 20);
static_assert(ceil_div(10, 4) == 3);
static_assert(align_up(17, 8) == 24);
static_assert(checked_cast<u8>(255) == 255);

struct Base {
  u8 value;
};

static_assert(sizeof(Base) == sizeof(u8));

using SequenceView = std::span<const Base>;

struct SequencePair {
  SequenceView query;
  SequenceView target;
};

enum class Alphabet {
  Dna4,
};

} // namespace actoralign
