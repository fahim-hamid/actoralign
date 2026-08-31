#pragma once

#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "base.h"

namespace actoralign {

struct SequenceId {
  u32 value;
};

class SequenceStore {
public:
  [[nodiscard]] usize size() const noexcept {
    return sequence_offsets_.size() - 1;
  }

  [[nodiscard]] SequenceView sequence(SequenceId sequence_id) const noexcept {
    const usize id = sequence_id.value;
    if (id + 1 >= sequence_offsets_.size()) {
      return {};
    }

    const usize begin = sequence_offsets_[id];
    const usize end = sequence_offsets_[id + 1];
    return SequenceView(bases_).subspan(begin, end - begin);
  }

  [[nodiscard]] std::span<const char> header(SequenceId sequence_id) const noexcept {
    const usize id = sequence_id.value;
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

  [[nodiscard]] static std::expected<SequenceStore, std::string> from_fasta(std::string_view path);

private:
  SequenceStore() = default;

  std::vector<Base> bases_;
  std::vector<char> headers_;
  std::vector<u32> sequence_offsets_;
  std::vector<u32> header_offsets_;
};

} // namespace actoralign
