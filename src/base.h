#pragma once

#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <print>
#include <span>
#include <string_view>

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

constexpr usize CACHE_LINE = 64;
constexpr usize ARENA_RESERVE = usize{64} << 30;

template <typename... Args>
[[noreturn]] void fatal(std::format_string<Args...> format, Args &&...args) {
  std::println(stderr, "error: {}", std::format(format, std::forward<Args>(args)...));
  std::exit(1);
}

constexpr usize ceil_div(usize numerator, usize denominator) {
  return numerator / denominator + static_cast<usize>(numerator % denominator != 0);
}

constexpr usize align_up(usize value, usize alignment) {
  return ceil_div(value, alignment) * alignment;
}

// Bump allocator over one reserved virtual range. Pages commit on first use.
struct Arena {
  std::byte *base = nullptr;
  usize reserved = 0;
  usize committed = 0;
  usize offset = 0;
  usize page = 0;

  Arena();
  ~Arena();
  Arena(const Arena &) = delete;
  Arena &operator=(const Arena &) = delete;
};

void *arena_push_bytes(Arena *arena, usize size, usize alignment = CACHE_LINE);

template <typename T>
T *arena_push(Arena *arena, usize count) {
  return static_cast<T *>(arena_push_bytes(arena, sizeof(T) * count));
}

template <typename T>
std::span<T> arena_push_span(Arena *arena, usize count) {
  return {arena_push<T>(arena, count), count};
}

struct ArenaTemp {
  Arena *arena;
  usize mark;
  explicit ArenaTemp(Arena *arena)
      : arena(arena),
        mark(arena->offset) {}
  ~ArenaTemp() {
    arena->offset = mark;
  }
  ArenaTemp(const ArenaTemp &) = delete;
  ArenaTemp &operator=(const ArenaTemp &) = delete;
};

usize os_processor_count();
std::span<const u32> os_worker_cpus();
bool os_bind_thread(u32 cpu);

} // namespace actoralign
