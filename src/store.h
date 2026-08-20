#pragma once

#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "base.h"

namespace actoralign {

struct SequenceId {
  u32 id;
};

// Storage for all sequences
class SequenceStore {
public:
  [[nodiscard]] usize size() const noexcept {
    return sequence_offsets_.size() - 1;
  }

  // Returns an empty span if Sequence is not in store or invalid.
  [[nodiscard]] std::span<const Base>
  sequence(SequenceId handle) const noexcept {
    const usize id = handle.id;
    if (id + 1 >= sequence_offsets_.size()) {
      return {};
    }

    const usize begin = sequence_offsets_[id];
    const usize end = sequence_offsets_[id + 1];
    return std::span<const Base>(bases_).subspan(begin, end - begin);
  }

  [[nodiscard]] std::span<const char> header(SequenceId handle) const noexcept {
    const usize id = handle.id;
    if (id + 1 >= header_offsets_.size()) {
      return {};
    }

    const usize begin = header_offsets_[id];
    const usize end = header_offsets_[id + 1];
    return std::span<const char>(headers_).subspan(begin, end - begin);
  }

  [[nodiscard]] static SequenceStore empty() {
    SequenceStore store;
    store.sequence_offsets_.push_back(0);
    store.header_offsets_.push_back(0);
    return store;
  }

  [[nodiscard]] static std::expected<SequenceStore, std::string>
  from_fasta(std::string_view path);

private:
  SequenceStore() = default;

  // Bases and headers of all sequences, stored contiguously.
  std::vector<Base> bases_;
  std::vector<char> headers_;
  std::vector<u32> sequence_offsets_;
  std::vector<u32> header_offsets_;
};

} // namespace actoralign
