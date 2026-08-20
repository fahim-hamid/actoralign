#include "store.h"

#include <cctype>
#include <fstream>
#include <limits>

namespace actoralign {

std::expected<SequenceStore, std::string>
SequenceStore::from_fasta(std::string_view path) {
  std::ifstream input(std::string(path), std::ios::binary);
  if (!input) {
    return std::unexpected("unable to open FASTA file: " + std::string(path));
  }

  input.seekg(0, std::ios::end);
  const std::streamoff file_size = input.tellg();
  if (file_size < 0 ||
      static_cast<u64>(file_size) > std::numeric_limits<usize>::max()) {
    return std::unexpected("unable to determine FASTA file size: " +
                           std::string(path));
  }
  input.seekg(0);

  std::string file(static_cast<usize>(file_size), '\0');
  input.read(file.data(), file.size());
  if (!input && !input.eof()) {
    return std::unexpected("unable to read FASTA file: " + std::string(path));
  }

  SequenceStore store = empty();
  store.bases_.reserve(file.size());
  store.headers_.reserve(file.size());

  usize offset = 0;
  while (offset < file.size()) {
    if (file[offset] == '\r' || file[offset] == '\n') {
      ++offset;
      continue;
    }
    if (file[offset] != '>') {
      return std::unexpected("expected FASTA header at byte " +
                             std::to_string(offset));
    }

    ++offset;
    const usize header_begin = offset;
    while (offset < file.size() && file[offset] != '\r' &&
           file[offset] != '\n') {
      ++offset;
    }
    store.headers_.insert(store.headers_.end(), file.begin() + header_begin,
                          file.begin() + offset);

    while (offset < file.size() && file[offset] != '>') {
      const unsigned char c = static_cast<unsigned char>(file[offset++]);
      if (std::isspace(c)) {
        continue;
      }

      Base base;
      switch (c | 0x20) {
      case 'a':
        base.val = 0;
        break;
      case 'c':
        base.val = 1;
        break;
      case 'g':
        base.val = 2;
        break;
      case 't':
        base.val = 3;
        break;
      default:
        return std::unexpected("invalid DNA base at byte " +
                               std::to_string(offset - 1));
      }
      store.bases_.push_back(base);
    }

    if (store.bases_.size() > std::numeric_limits<u32>::max() ||
        store.headers_.size() > std::numeric_limits<u32>::max() ||
        store.sequence_offsets_.size() > std::numeric_limits<u32>::max()) {
      return std::unexpected("FASTA file exceeds SequenceStore capacity");
    }
    store.sequence_offsets_.push_back(static_cast<u32>(store.bases_.size()));
    store.header_offsets_.push_back(static_cast<u32>(store.headers_.size()));
  }

  return store;
}

} // namespace actoralign
