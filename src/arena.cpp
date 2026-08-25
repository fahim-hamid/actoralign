#include "arena.h"

#include <algorithm>
#include <bit>
#include <cerrno>
#include <cstdio>
#include <cstdlib>
#include <print>

#ifdef _WIN32
#include <windows.h>
#else
#include <sys/mman.h>
#include <unistd.h>
#endif

namespace actoralign {

namespace {
constexpr usize default_reservation() {
  if constexpr (sizeof(void *) >= 8) {
    return usize{64} << 30;
  }
  return usize{512} << 20;
}
} // namespace

Arena::Arena() : Arena(default_reservation()) {}

Arena::Arena(usize reserve_size) {
#ifdef _WIN32
  SYSTEM_INFO system_info{};
  GetSystemInfo(&system_info);
  page_size_ = system_info.dwPageSize;
#else
  const long page_size = sysconf(_SC_PAGESIZE);
  if (page_size <= 0) {
    std::print(stderr, "Arena: failed to get page size (errno {})\n", errno);
    std::abort();
  }
  page_size_ = static_cast<usize>(page_size);
#endif

  reserved_ = checked_mul(
      checked_add(reserve_size, page_size_ - 1) / page_size_, page_size_);

#ifdef _WIN32
  base_ = static_cast<std::byte *>(
      VirtualAlloc(nullptr, reserved_, MEM_RESERVE, PAGE_NOACCESS));
  if (base_ == nullptr) {
    std::print(stderr, "Arena: failed to reserve {} bytes (error {})\n",
               reserved_, GetLastError());
    std::abort();
  }
#else
  void *mapping =
      mmap(nullptr, reserved_, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (mapping == MAP_FAILED) {
    std::print(stderr, "Arena: failed to reserve {} bytes (errno {})\n",
               reserved_, errno);
    std::abort();
  }
  base_ = static_cast<std::byte *>(mapping);
#endif
}

Arena::~Arena() noexcept {
  if (base_ == nullptr) {
    return;
  }

#ifdef _WIN32
  VirtualFree(base_, 0, MEM_RELEASE);
#else
  munmap(base_, reserved_);
#endif
}

void *Arena::allocate_bytes(usize size, usize alignment) {
  if (size == 0) {
    return nullptr;
  }

  if (!std::has_single_bit(alignment)) {
    std::print(stderr, "Arena: alignment {} is not a power of two\n",
               alignment);
    std::abort();
  }

  const auto address = reinterpret_cast<std::uintptr_t>(base_ + offset_);
  const usize misalignment = address & (alignment - 1);
  const usize padding = misalignment == 0 ? 0 : alignment - misalignment;
  const usize aligned_offset = checked_add(offset_, padding);
  const usize end = checked_add(aligned_offset, size);

  if (end > reserved_) {
    std::print(stderr,
               "Arena: exhausted reservation "
               "(requested {}, used {}, reserved {})\n",
               size, offset_, reserved_);
    std::abort();
  }

  if (end > committed_) {
    commit_to(end);
  }

  void *allocation = base_ + aligned_offset;
  offset_ = end;
  peak_ = std::max(peak_, offset_);
  return allocation;
}

void Arena::rewind(usize marker) noexcept {
  if (marker > offset_) {
    std::print(stderr, "Arena: invalid rewind marker {} (current {})\n", marker,
               offset_);
    std::abort();
  }
  offset_ = marker;
}

void Arena::commit_to(usize required_size) {
  const usize new_committed = checked_mul(
      checked_add(required_size, page_size_ - 1) / page_size_, page_size_);
  const usize commit_size = new_committed - committed_;
  void *commit_start = base_ + committed_;

#ifdef _WIN32
  if (VirtualAlloc(commit_start, commit_size, MEM_COMMIT, PAGE_READWRITE) ==
      nullptr) {
    std::print(stderr, "Arena: failed to commit {} bytes (error {})\n",
               commit_size, GetLastError());
    std::abort();
  }
#else
  if (mprotect(commit_start, commit_size, PROT_READ | PROT_WRITE) != 0) {
    std::print(stderr, "Arena: failed to commit {} bytes (errno {})\n",
               commit_size, errno);
    std::abort();
  }
#endif

  committed_ = new_committed;
}

} // namespace actoralign
