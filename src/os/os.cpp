#include "os/os.h"

#include <algorithm>
#include <bit>
#include <cerrno>
#include <map>
#include <thread>
#include <tuple>
#include <vector>

#ifdef _WIN32
#include <windows.h>
#elif defined(__APPLE__)
#include <sys/mman.h>
#include <sys/sysctl.h>
#include <unistd.h>
#else
#include <charconv>
#include <filesystem>
#include <fstream>
#include <sched.h>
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
struct CpuTopology {
  std::vector<u32> workers;
  usize physical_count = 0;
};

struct Core {
  u32 node;
  std::vector<u32> threads;
};

bool read_u32(const std::filesystem::path &path, u32 &value) {
  std::ifstream input{path};
  return static_cast<bool>(input >> value);
}

u32 cpu_node(u32 cpu, u32 fallback) {
  const std::filesystem::path path =
      std::filesystem::path{"/sys/devices/system/cpu"} / std::format("cpu{}", cpu);
  std::error_code error;
  for (std::filesystem::directory_iterator entry{path, error}, end; entry != end && !error;
       entry.increment(error)) {
    const std::string name = entry->path().filename().string();
    if (!name.starts_with("node")) {
      continue;
    }
    u32 node = 0;
    const std::string_view number{name.data() + 4, name.size() - 4};
    const auto parsed = std::from_chars(number.data(), number.data() + number.size(), node);
    if (parsed.ec == std::errc{} && parsed.ptr == number.data() + number.size()) {
      return node;
    }
  }
  return fallback;
}

CpuTopology detect_topology() {
  cpu_set_t allowed;
  CPU_ZERO(&allowed);
  if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0) {
    return {};
  }

  std::map<std::tuple<u32, u32>, Core> cores;
  std::vector<u32> allowed_cpus;
  for (u32 cpu = 0; cpu < CPU_SETSIZE; ++cpu) {
    if (!CPU_ISSET(cpu, &allowed)) {
      continue;
    }
    allowed_cpus.push_back(cpu);
  }
  for (const u32 cpu : allowed_cpus) {
    const std::filesystem::path topology =
        std::filesystem::path{"/sys/devices/system/cpu"} / std::format("cpu{}/topology", cpu);
    u32 package = 0;
    u32 core = 0;
    if (!read_u32(topology / "physical_package_id", package) ||
        !read_u32(topology / "core_id", core)) {
      const usize count = allowed_cpus.size();
      return {.workers = std::move(allowed_cpus), .physical_count = count};
    }
    auto [position, inserted] =
        cores.try_emplace(std::tuple{package, core}, Core{cpu_node(cpu, package), {}});
    position->second.threads.push_back(cpu);
  }

  std::map<u32, std::vector<Core>> nodes;
  usize maximum_cores = 0;
  usize maximum_siblings = 0;
  for (auto &[_, core] : cores) {
    std::ranges::sort(core.threads);
    maximum_siblings = std::max(maximum_siblings, core.threads.size());
    nodes[core.node].push_back(std::move(core));
  }
  for (const auto &[_, node_cores] : nodes) {
    maximum_cores = std::max(maximum_cores, node_cores.size());
  }

  CpuTopology result;
  result.physical_count = cores.size();
  result.workers.reserve(allowed_cpus.size());
  for (usize sibling = 0; sibling < maximum_siblings; ++sibling) {
    for (usize core_index = 0; core_index < maximum_cores; ++core_index) {
      for (const auto &[_, node_cores] : nodes) {
        if (core_index < node_cores.size() && sibling < node_cores[core_index].threads.size()) {
          result.workers.push_back(node_cores[core_index].threads[sibling]);
        }
      }
    }
  }
  return result;
}

const CpuTopology &cpu_topology() {
  static const CpuTopology topology = detect_topology();
  return topology;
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
  const usize physical = cpu_topology().physical_count;
  if (physical != 0) {
    return physical;
  }
#endif
  return logical;
}

std::span<const u32> os::worker_cpus() noexcept {
#ifdef __linux__
  return cpu_topology().workers;
#else
  return {};
#endif
}

bool os::bind_current_thread(u32 cpu) noexcept {
#ifdef __linux__
  if (cpu >= CPU_SETSIZE) {
    return false;
  }
  cpu_set_t selected;
  CPU_ZERO(&selected);
  CPU_SET(cpu, &selected);
  return sched_setaffinity(0, sizeof(selected), &selected) == 0;
#else
  static_cast<void>(cpu);
  return false;
#endif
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
