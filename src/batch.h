#pragma once

#include <vector>

#include "store.h"

namespace actoralign {

struct BatchConfig {
  usize max_batch_size = 16;
};

struct BatchInfo {
  usize pair_begin;
  usize pair_end;
};

struct SequencePairId {
  SequenceId query;
  SequenceId target;
};

struct Batches {
  std::vector<SequencePairId> pairs;
  std::vector<BatchInfo> batches;
};

[[nodiscard]] Batches batch(const SequenceStore &queries,
                            const SequenceStore &targets,
                            BatchConfig config);

} // namespace actoralign
