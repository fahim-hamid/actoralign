#include "os/os.h"

#include <algorithm>
#include <bit>
#include <cerrno>
#include <thread>

#ifdef _WIN32
#include <windows.h>
#elif defined(__APPLE__)
#include <sys/mman.h>
#include <sys/sysctl.h>
#include <unistd.h>
#else
#include <charconv>
#include <fstream>
#include <string>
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

#ifdef __linux__
usize cpu_list_count(std::string_view list) {
  usize count = 0;
  while (!list.empty()) {
    const usize separator = list.find(',');
    const std::string_view entry = list.substr(0, separator);
    const usize dash = entry.find('-');
    const std::string_view first_text = entry.substr(0, dash);
    const std::string_view last_text =
        dash == std::string_view::npos ? first_text : entry.substr(dash + 1);
    u32 first = 0;
    u32 last = 0;
    const auto first_result =
        std::from_chars(first_text.data(), first_text.data() + first_text.size(), first);
    const auto last_result =
        std::from_chars(last_text.data(), last_text.data() + last_text.size(), last);
    if (first_result.ec != std::errc{} || last_result.ec != std::errc{} || last < first) {
      return 0;
    }
    count = checked_add(count, static_cast<usize>(last - first) + 1);
    if (separator == std::string_view::npos) {
      break;
    }
    list.remove_prefix(separator + 1);
  }
  return count;
}
#endif
} // namespace

usize os::processor_count() noexcept {
  const usize logical = std::max<usize>(1, std::thread::hardware_concurrency());
#ifdef __APPLE__
  u32 physical = 0;
  usize size = sizeof(physical);
  if (sysctlbyname("hw.physicalcpu", &physical, &size, nullptr, 0) == 0 && physical != 0) {
    return physical;
  }
#elif defined(__linux__)
  std::ifstream siblings_file{"/sys/devices/system/cpu/cpu0/topology/thread_siblings_list"};
  std::string siblings_text;
  if (siblings_file >> siblings_text) {
    const usize siblings = cpu_list_count(siblings_text);
    if (siblings != 0) {
      return std::max<usize>(1, logical / siblings);
    }
  }
#endif
  return logical;
}

Arena::Arena()
    : Arena(default_reservation()) {}

Arena::Arena(usize reserve_size) {
  AA_CHECK(reserve_size != 0, "Arena: reservation must be greater than zero");
#ifdef _WIN32
  SYSTEM_INFO system_info{};
  GetSystemInfo(&system_info);
  page_size_ = system_info.dwPageSize;
#else
  const long page_size = sysconf(_SC_PAGESIZE);
  if (page_size <= 0) {
    AA_PANIC("Arena: failed to get page size (errno {})", errno);
  }
  page_size_ = static_cast<usize>(page_size);
#endif

  reserved_ = align_up(reserve_size, page_size_);

#ifdef _WIN32
  base_ = static_cast<std::byte *>(VirtualAlloc(nullptr, reserved_, MEM_RESERVE, PAGE_NOACCESS));
  if (base_ == nullptr) {
    AA_PANIC("Arena: failed to reserve {} bytes (error {})", reserved_, GetLastError());
  }
#else
  void *mapping = mmap(nullptr, reserved_, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (mapping == MAP_FAILED) {
    AA_PANIC("Arena: failed to reserve {} bytes (errno {})", reserved_, errno);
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

  AA_CHECK(std::has_single_bit(alignment), "Arena: alignment {} is not a power of two", alignment);

  const auto address = reinterpret_cast<std::uintptr_t>(base_ + offset_);
  const usize misalignment = address & (alignment - 1);
  const usize padding = misalignment == 0 ? 0 : alignment - misalignment;
  const usize aligned_offset = checked_add(offset_, padding);
  const usize end = checked_add(aligned_offset, size);

  AA_CHECK(end <= reserved_,
           "Arena: exhausted reservation (requested {}, used {}, reserved {})",
           size,
           offset_,
           reserved_);

  if (end > committed_) {
    commit_to(end);
  }

  void *allocation = base_ + aligned_offset;
  offset_ = end;
  return allocation;
}

void Arena::rewind(usize marker) noexcept {
  AA_CHECK(marker <= offset_, "Arena: invalid rewind marker {} (current {})", marker, offset_);
  offset_ = marker;
}

void Arena::commit_to(usize required_size) {
  const usize new_committed = align_up(required_size, page_size_);
  const usize commit_size = new_committed - committed_;
  void *commit_start = base_ + committed_;

#ifdef _WIN32
  if (VirtualAlloc(commit_start, commit_size, MEM_COMMIT, PAGE_READWRITE) == nullptr) {
    AA_PANIC("Arena: failed to commit {} bytes (error {})", commit_size, GetLastError());
  }
#else
  if (mprotect(commit_start, commit_size, PROT_READ | PROT_WRITE) != 0) {
    AA_PANIC("Arena: failed to commit {} bytes (errno {})", commit_size, errno);
  }
#endif

  committed_ = new_committed;
}

} // namespace actoralign
