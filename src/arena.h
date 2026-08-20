#pragma once

#include <cstddef>
#include <type_traits>

#include "base.h"

namespace actoralign {

class Arena {
public:
  explicit Arena(usize reserve_size);
  ~Arena() noexcept;

  Arena(const Arena &) = delete;
  Arena &operator=(const Arena &) = delete;
  Arena(Arena &&) = delete;
  Arena &operator=(Arena &&) = delete;

  [[nodiscard]] void *
  allocate_bytes(usize size, usize alignment = alignof(std::max_align_t));

  template <typename T>
    requires(std::is_trivial_v<T> && std::is_standard_layout_v<T>)
  [[nodiscard]] T *allocate(usize count = 1) {
    return static_cast<T *>(
        allocate_bytes(checked_mul(sizeof(T), count), alignof(T)));
  }

  void reset() noexcept { offset_ = 0; }

  [[nodiscard]] usize mark() const noexcept { return offset_; }

  void rewind(usize marker);

private:
  void commit_to(usize required_size);

  std::byte *base_ = nullptr;
  usize reserved_ = 0;
  usize committed_ = 0;
  usize offset_ = 0;
  usize page_size_ = 0;
};

} // namespace actoralign
