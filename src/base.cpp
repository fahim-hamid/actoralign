#include "base.h"

#include <algorithm>
#include <map>
#include <sys/mman.h>
#include <thread>
#include <tuple>
#include <unistd.h>
#include <vector>

#ifdef __APPLE__
#include <sys/sysctl.h>
#else
#include <charconv>
#include <filesystem>
#include <fstream>
#include <sched.h>
#include <string>
#endif

namespace actoralign {

Arena::Arena() {
  page = static_cast<usize>(sysconf(_SC_PAGESIZE));
  reserved = align_up(ARENA_RESERVE, page);
  void *mapping = mmap(nullptr, reserved, PROT_NONE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
  if (mapping == MAP_FAILED)
    fatal("arena reservation failed");
  base = static_cast<std::byte *>(mapping);
}

Arena::~Arena() {
  munmap(base, reserved);
}

void *arena_push_bytes(Arena *arena, usize size, usize alignment) {
  const auto address = reinterpret_cast<std::uintptr_t>(arena->base + arena->offset);
  const usize begin = arena->offset + (-address & (alignment - 1));
  const usize end = begin + size;
  if (end > arena->reserved)
    fatal("arena exhausted");
  if (end > arena->committed) {
    const usize committed = align_up(end, arena->page);
    void *start = arena->base + arena->committed;
    if (mprotect(start, committed - arena->committed, PROT_READ | PROT_WRITE) != 0)
      fatal("arena commit failed");
    arena->committed = committed;
  }
  arena->offset = end;
  return arena->base + begin;
}

#ifdef __linux__
struct CpuTopology {
  std::vector<u32> workers;
  usize physical = 0;
};

static bool read_u32(const std::filesystem::path &path, u32 &value) {
  std::ifstream input{path};
  return static_cast<bool>(input >> value);
}

static u32 cpu_node(u32 cpu, u32 fallback) {
  const auto path = std::filesystem::path{"/sys/devices/system/cpu"} / std::format("cpu{}", cpu);
  std::error_code error;
  for (std::filesystem::directory_iterator entry{path, error}, end; entry != end && !error;
       entry.increment(error)) {
    const std::string name = entry->path().filename().string();
    if (!name.starts_with("node"))
      continue;
    u32 node = 0;
    const std::string_view number{name.data() + 4, name.size() - 4};
    const auto parsed = std::from_chars(number.data(), number.data() + number.size(), node);
    if (parsed.ec == std::errc{} && parsed.ptr == number.data() + number.size())
      return node;
  }
  return fallback;
}

// Worker order interleaves NUMA nodes and visits every physical core before any SMT sibling.
static CpuTopology detect_topology() {
  struct Core {
    u32 node;
    std::vector<u32> threads;
  };
  cpu_set_t allowed;
  CPU_ZERO(&allowed);
  if (sched_getaffinity(0, sizeof(allowed), &allowed) != 0)
    return {};
  std::vector<u32> allowed_cpus;
  for (u32 cpu = 0; cpu < CPU_SETSIZE; ++cpu)
    if (CPU_ISSET(cpu, &allowed))
      allowed_cpus.push_back(cpu);

  std::map<std::tuple<u32, u32>, Core> cores;
  for (const u32 cpu : allowed_cpus) {
    const auto topology =
        std::filesystem::path{"/sys/devices/system/cpu"} / std::format("cpu{}/topology", cpu);
    u32 package = 0;
    u32 core = 0;
    if (!read_u32(topology / "physical_package_id", package) ||
        !read_u32(topology / "core_id", core)) {
      const usize count = allowed_cpus.size();
      return {.workers = std::move(allowed_cpus), .physical = count};
    }
    auto [position, inserted] =
        cores.try_emplace(std::tuple{package, core}, Core{cpu_node(cpu, package), {}});
    position->second.threads.push_back(cpu);
  }

  std::map<u32, std::vector<Core>> nodes;
  usize most_cores = 0;
  usize most_siblings = 0;
  for (auto &[_, core] : cores) {
    std::ranges::sort(core.threads);
    most_siblings = std::max(most_siblings, core.threads.size());
    nodes[core.node].push_back(std::move(core));
  }
  for (const auto &[_, node_cores] : nodes)
    most_cores = std::max(most_cores, node_cores.size());

  CpuTopology result{.workers = {}, .physical = cores.size()};
  for (usize sibling = 0; sibling < most_siblings; ++sibling)
    for (usize index = 0; index < most_cores; ++index)
      for (const auto &[_, node_cores] : nodes)
        if (index < node_cores.size() && sibling < node_cores[index].threads.size())
          result.workers.push_back(node_cores[index].threads[sibling]);
  return result;
}

static const CpuTopology &cpu_topology() {
  static const CpuTopology topology = detect_topology();
  return topology;
}
#endif

usize os_processor_count() {
  const usize logical = std::max<usize>(1, std::thread::hardware_concurrency());
#ifdef __APPLE__
  u32 physical = 0;
  usize size = sizeof(physical);
  if (sysctlbyname("hw.physicalcpu", &physical, &size, nullptr, 0) == 0 && physical != 0)
    return physical;
#elif defined(__linux__)
  if (cpu_topology().physical != 0)
    return cpu_topology().physical;
#endif
  return logical;
}

std::span<const u32> os_worker_cpus() {
#ifdef __linux__
  return cpu_topology().workers;
#else
  return {};
#endif
}

bool os_bind_thread(u32 cpu) {
#ifdef __linux__
  if (cpu >= CPU_SETSIZE)
    return false;
  cpu_set_t selected;
  CPU_ZERO(&selected);
  CPU_SET(cpu, &selected);
  return sched_setaffinity(0, sizeof(selected), &selected) == 0;
#else
  (void)cpu;
  return false;
#endif
}

} // namespace actoralign
