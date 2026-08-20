#pragma once

#include <utility>
#include <vector>

#include "store.h"

namespace actoralign {

struct BatchConfig {
  usize max_batch_size = 16;
};

struct BatchInfo {
  usize first_pair;
  // Exclusive.
  usize last_pair;
};

struct Batches {
  std::vector<std::pair<SequenceId, SequenceId>> pairs;
  std::vector<BatchInfo> batches;
};

Batches batch(const SequenceStore &queries, const SequenceStore &targets,
              BatchConfig config);

} // namespace actoralign
