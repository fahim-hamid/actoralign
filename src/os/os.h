#pragma once

#include <cstddef>
#include <span>
#include <type_traits>

#include "base.h"

namespace actoralign {

namespace os {

[[nodiscard]] usize processor_count() noexcept;
[[nodiscard]] std::span<const u32> worker_cpus() noexcept;
[[nodiscard]] bool bind_current_thread(u32 cpu) noexcept;

} // namespace os

class Arena {
public:
  Arena();
  explicit Arena(usize reserve_size);
  ~Arena() noexcept;

  Arena(const Arena &) = delete;
  Arena &operator=(const Arena &) = delete;
  Arena(Arena &&) = delete;
  Arena &operator=(Arena &&) = delete;

  [[nodiscard]] void *allocate_bytes(usize size, usize alignment = alignof(std::max_align_t));

  template <typename T>
    requires(std::is_trivial_v<T> && std::is_standard_layout_v<T>)
  [[nodiscard]] T *allocate(usize count = 1) {
    return static_cast<T *>(allocate_bytes(checked_mul(sizeof(T), count), alignof(T)));
  }

  template <typename T>
    requires(std::is_trivial_v<T> && std::is_standard_layout_v<T>)
  [[nodiscard]] std::span<T> allocate_span(usize count) {
    return {allocate<T>(count), count};
  }

  void reset() noexcept {
    offset_ = 0;
  }

  [[nodiscard]] usize mark() const noexcept {
    return offset_;
  }
  [[nodiscard]] usize used() const noexcept {
    return offset_;
  }

  void rewind(usize marker) noexcept;

private:
  void commit_to(usize required_size);

  std::byte *base_ = nullptr;
  usize reserved_ = 0;
  usize committed_ = 0;
  usize offset_ = 0;
  usize page_size_ = 0;
};

class ArenaFrame {
public:
  explicit ArenaFrame(Arena &arena) noexcept
      : arena_(arena),
        marker_(arena.mark()) {}
  ~ArenaFrame() noexcept {
    arena_.rewind(marker_);
  }

  ArenaFrame(const ArenaFrame &) = delete;
  ArenaFrame &operator=(const ArenaFrame &) = delete;

private:
  Arena &arena_;
  usize marker_;
};

} // namespace actoralign
