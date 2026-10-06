#include "instrument.h"

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <mutex>
#include <new>
#include <string>

namespace actoralign::instrument {
namespace {

constexpr usize metric_count = static_cast<usize>(Metric::Count);
constexpr usize counter_count = static_cast<usize>(Counter::Count);

constexpr std::array metric_names{
    "run",
    "input",
    "parse",
    "batch_build",
    "batch",
    "actor_compute",
    "kernel",
    "traceback",
    "traceback_dp",
    "cigar",
    "actor_coordinator",
    "actor_output",
    "output",
};

constexpr std::array counter_names{
    "queries",
    "targets",
    "pairs",
    "batches",
    "workers",
    "alignments",
    "cigar_ops",
    "traceback_attempts",
    "traceback_failures",
};

struct MetricData {
  u64 count = 0;
  u64 inclusive_ns = 0;
  u64 self_ns = 0;
  u64 work = 0;
  u64 min_ns = std::numeric_limits<u64>::max();
  u64 max_ns = 0;
  double duration_squared_sum = 0;
  u64 rate_count = 0;
  double rate_sum = 0;
  double rate_squared_sum = 0;
};

struct ThreadData {
  std::array<MetricData, metric_count> metrics;
  std::array<u64, counter_count> counters{};
  ThreadData *next = nullptr;
};

std::atomic<bool> enabled = false;
std::once_flag initialization;
std::mutex registry_mutex;
ThreadData *threads = nullptr;
std::string output_path;

thread_local ThreadData *local_data = nullptr;
thread_local Scope *current_scope = nullptr;

u64 timestamp() noexcept {
  return static_cast<u64>(std::chrono::duration_cast<std::chrono::nanoseconds>(
                              std::chrono::steady_clock::now().time_since_epoch())
                              .count());
}

ThreadData *local() noexcept {
  if (local_data == nullptr) {
    local_data = new (std::nothrow) ThreadData;
    if (local_data == nullptr) {
      return nullptr;
    }
    try {
      const std::lock_guard lock(registry_mutex);
      local_data->next = threads;
      threads = local_data;
    } catch (...) {
      delete local_data;
      local_data = nullptr;
    }
  }
  return local_data;
}

void add(MetricData &target, const MetricData &source) {
  target.count += source.count;
  target.inclusive_ns += source.inclusive_ns;
  target.self_ns += source.self_ns;
  target.work += source.work;
  target.min_ns = std::min(target.min_ns, source.min_ns);
  target.max_ns = std::max(target.max_ns, source.max_ns);
  target.duration_squared_sum += source.duration_squared_sum;
  target.rate_count += source.rate_count;
  target.rate_sum += source.rate_sum;
  target.rate_squared_sum += source.rate_squared_sum;
}

void finish() noexcept {
  if (!enabled.exchange(false, std::memory_order_relaxed)) {
    return;
  }

  try {
    std::array<MetricData, metric_count> metrics;
    std::array<u64, counter_count> counters{};
    {
      const std::lock_guard lock(registry_mutex);
      for (ThreadData *thread = threads; thread != nullptr; thread = thread->next) {
        for (usize index = 0; index < metric_count; ++index) {
          add(metrics[index], thread->metrics[index]);
        }
        for (usize index = 0; index < counter_count; ++index) {
          counters[index] += thread->counters[index];
        }
      }
    }

    const std::filesystem::path path(output_path);
    if (const auto parent = path.parent_path(); !parent.empty()) {
      std::filesystem::create_directories(parent);
    }
    const std::filesystem::path temporary = path.string() + ".tmp";
    std::ofstream output(temporary, std::ios::binary | std::ios::trunc);
    output << std::setprecision(17);
    output << "{\n  \"schema\": 1,\n  \"metrics\": {\n";
    for (usize index = 0; index < metric_count; ++index) {
      const MetricData &metric = metrics[index];
      const double duration_mean =
          metric.count == 0 ? 0 : static_cast<double>(metric.inclusive_ns) / metric.count;
      const double duration_variance = metric.count == 0
                                           ? 0
                                           : std::max(0.0,
                                                      metric.duration_squared_sum / metric.count -
                                                          duration_mean * duration_mean);
      const double mean = metric.rate_count == 0 ? 0 : metric.rate_sum / metric.rate_count;
      const double variance =
          metric.rate_count == 0
              ? 0
              : std::max(0.0, metric.rate_squared_sum / metric.rate_count - mean * mean);
      output << "    \"" << metric_names[index] << "\": {"
             << "\"count\": " << metric.count << ", "
             << "\"inclusive_ns\": " << metric.inclusive_ns << ", "
             << "\"self_ns\": " << metric.self_ns << ", "
             << "\"work\": " << metric.work << ", "
             << "\"work_rate\": "
             << (metric.inclusive_ns == 0 ? 0
                                          : static_cast<double>(metric.work) / metric.inclusive_ns)
             << ", "
             << "\"min_ns\": " << (metric.count == 0 ? 0 : metric.min_ns) << ", "
             << "\"max_ns\": " << metric.max_ns << ", "
             << "\"mean_ns\": " << duration_mean << ", "
             << "\"stddev_ns\": " << std::sqrt(duration_variance) << ", "
             << "\"rate_mean\": " << mean << ", "
             << "\"rate_stddev\": " << std::sqrt(variance) << "}"
             << (index + 1 == metric_count ? "\n" : ",\n");
    }
    output << "  },\n  \"counters\": {\n";
    for (usize index = 0; index < counter_count; ++index) {
      output << "    \"" << counter_names[index] << "\": " << counters[index]
             << (index + 1 == counter_count ? "\n" : ",\n");
    }
    output << "  }\n}\n";
    output.close();
    if (!output) {
      std::filesystem::remove(temporary);
      return;
    }
    std::filesystem::rename(temporary, path);
  } catch (...) {
  }
}

} // namespace

void init() noexcept {
  std::call_once(initialization, [] {
    const char *path = std::getenv("ACTORALIGN_METRICS");
    if (path == nullptr || *path == '\0') {
      return;
    }
    output_path = path;
    enabled.store(true, std::memory_order_relaxed);
    std::atexit(finish);
  });
}

void count(Counter counter, u64 value) noexcept {
  if (!enabled.load(std::memory_order_relaxed)) {
    return;
  }
  if (ThreadData *data = local(); data != nullptr) {
    data->counters[static_cast<usize>(counter)] += value;
  }
}

Scope::Scope(Metric metric, u64 work) noexcept
    : metric_(metric),
      work_(work) {
  if (!enabled.load(std::memory_order_relaxed)) {
    return;
  }
  if (local() == nullptr) {
    return;
  }
  parent_ = current_scope;
  current_scope = this;
  started_ = timestamp();
}

Scope::~Scope() {
  if (started_ == 0) {
    return;
  }
  const u64 elapsed = timestamp() - started_;
  current_scope = parent_;
  if (parent_ != nullptr) {
    parent_->children_ += elapsed;
  }

  MetricData &metric = local_data->metrics[static_cast<usize>(metric_)];
  ++metric.count;
  metric.inclusive_ns += elapsed;
  metric.self_ns += elapsed - children_;
  metric.work += work_;
  metric.min_ns = std::min(metric.min_ns, elapsed);
  metric.max_ns = std::max(metric.max_ns, elapsed);
  metric.duration_squared_sum += static_cast<double>(elapsed) * static_cast<double>(elapsed);
  if (work_ != 0 && elapsed != 0) {
    const double rate = static_cast<double>(work_) / static_cast<double>(elapsed);
    ++metric.rate_count;
    metric.rate_sum += rate;
    metric.rate_squared_sum += rate * rate;
  }
}

} // namespace actoralign::instrument
