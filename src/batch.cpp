#include "batch.h"

#include <algorithm>
#include <bit>
#include <cstdlib>

namespace actoralign {

Batches batch(const SequenceStore &queries, const SequenceStore &targets, BatchConfig config) {
  AA_CHECK(config.max_batch_size != 0, "batch size must be greater than zero");

  Batches result;
  const usize pair_count = checked_mul(queries.size(), targets.size());
  result.pairs.reserve(pair_count);
  result.batches.reserve(checked_add(pair_count, config.max_batch_size - 1) /
                         config.max_batch_size);

  for (usize query = 0; query < queries.size(); ++query) {
    for (usize target = 0; target < targets.size(); ++target) {
      result.pairs.push_back({
          .query = SequenceId{checked_cast<u32>(query)},
          .target = SequenceId{checked_cast<u32>(target)},
      });
    }
  }

  std::sort(result.pairs.begin(), result.pairs.end(), [&](const auto &lhs, const auto &rhs) {
    const usize lhs_query_length = queries.sequence(lhs.query).size();
    const usize lhs_target_length = targets.sequence(lhs.target).size();
    const usize rhs_query_length = queries.sequence(rhs.query).size();
    const usize rhs_target_length = targets.sequence(rhs.target).size();

    const int lhs_query_bucket = std::bit_width(lhs_query_length);
    const int rhs_query_bucket = std::bit_width(rhs_query_length);
    if (lhs_query_bucket != rhs_query_bucket) {
      return lhs_query_bucket > rhs_query_bucket;
    }

    const int lhs_target_bucket = std::bit_width(lhs_target_length);
    const int rhs_target_bucket = std::bit_width(rhs_target_length);
    if (lhs_target_bucket != rhs_target_bucket) {
      return lhs_target_bucket > rhs_target_bucket;
    }

    const u64 lhs_work = static_cast<u64>(lhs_query_length) * static_cast<u64>(lhs_target_length);
    const u64 rhs_work = static_cast<u64>(rhs_query_length) * static_cast<u64>(rhs_target_length);
    if (lhs_work != rhs_work) {
      return lhs_work > rhs_work;
    }
    if (lhs_query_length != rhs_query_length) {
      return lhs_query_length > rhs_query_length;
    }
    if (lhs.query.value != rhs.query.value) {
      return lhs.query.value < rhs.query.value;
    }
    return lhs.target.value < rhs.target.value;
  });

  usize first_pair = 0;
  while (first_pair < result.pairs.size()) {
    const auto &first = result.pairs[first_pair];
    const int query_bucket = std::bit_width(queries.sequence(first.query).size());
    const int target_bucket = std::bit_width(targets.sequence(first.target).size());

    usize bucket_end = first_pair + 1;
    while (bucket_end < result.pairs.size()) {
      const auto &pair = result.pairs[bucket_end];
      if (std::bit_width(queries.sequence(pair.query).size()) != query_bucket ||
          std::bit_width(targets.sequence(pair.target).size()) != target_bucket) {
        break;
      }
      ++bucket_end;
    }

    while (first_pair < bucket_end) {
      const usize remaining = bucket_end - first_pair;
      const usize batch_size = std::min(remaining, config.max_batch_size);
      result.batches.push_back({
          .pair_begin = first_pair,
          .pair_end = first_pair + batch_size,
      });
      first_pair += batch_size;
    }
  }

  return result;
}

} // namespace actoralign
