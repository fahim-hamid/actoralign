#include "batch.h"

#include <algorithm>
#include <bit>
#include <cstdlib>

namespace actoralign {

Batches batch(const SequenceStore &queries, const SequenceStore &targets,
              BatchConfig config) {
  Batches result;
  const usize pair_count = checked_mul(queries.size(), targets.size());
  result.pairs.reserve(pair_count);
  result.batches.reserve(checked_add(pair_count, config.max_batch_size - 1) /
                         config.max_batch_size);

  for (usize query = 0; query < queries.size(); ++query) {
    for (usize target = 0; target < targets.size(); ++target) {
      result.pairs.emplace_back(SequenceId{static_cast<u32>(query)},
                                SequenceId{static_cast<u32>(target)});
    }
  }

  std::sort(
      result.pairs.begin(), result.pairs.end(),
      [&](const auto &lhs, const auto &rhs) {
        const usize lhs_query_length = queries.sequence(lhs.first).size();
        const usize lhs_target_length = targets.sequence(lhs.second).size();
        const usize rhs_query_length = queries.sequence(rhs.first).size();
        const usize rhs_target_length = targets.sequence(rhs.second).size();

        const unsigned lhs_query_bucket = std::bit_width(lhs_query_length);
        const unsigned rhs_query_bucket = std::bit_width(rhs_query_length);
        if (lhs_query_bucket != rhs_query_bucket) {
          return lhs_query_bucket > rhs_query_bucket;
        }

        const unsigned lhs_target_bucket = std::bit_width(lhs_target_length);
        const unsigned rhs_target_bucket = std::bit_width(rhs_target_length);
        if (lhs_target_bucket != rhs_target_bucket) {
          return lhs_target_bucket > rhs_target_bucket;
        }

        const u64 lhs_work = static_cast<u64>(lhs_query_length) *
                             static_cast<u64>(lhs_target_length);
        const u64 rhs_work = static_cast<u64>(rhs_query_length) *
                             static_cast<u64>(rhs_target_length);
        if (lhs_work != rhs_work) {
          return lhs_work > rhs_work;
        }
        if (lhs_query_length != rhs_query_length) {
          return lhs_query_length > rhs_query_length;
        }
        if (lhs.first.id != rhs.first.id) {
          return lhs.first.id < rhs.first.id;
        }
        return lhs.second.id < rhs.second.id;
      });

  usize first_pair = 0;
  while (first_pair < result.pairs.size()) {
    const auto &first = result.pairs[first_pair];
    const unsigned query_bucket =
        std::bit_width(queries.sequence(first.first).size());
    const unsigned target_bucket =
        std::bit_width(targets.sequence(first.second).size());

    usize bucket_end = first_pair + 1;
    while (bucket_end < result.pairs.size()) {
      const auto &pair = result.pairs[bucket_end];
      if (std::bit_width(queries.sequence(pair.first).size()) != query_bucket ||
          std::bit_width(targets.sequence(pair.second).size()) !=
              target_bucket) {
        break;
      }
      ++bucket_end;
    }

    while (first_pair < bucket_end) {
      const usize remaining = bucket_end - first_pair;
      const usize batch_size = std::min(remaining, config.max_batch_size);
      result.batches.push_back(BatchInfo{first_pair, first_pair + batch_size});
      first_pair += batch_size;
    }
  }

  return result;
}

} // namespace actoralign
