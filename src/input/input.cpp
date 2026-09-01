#include "input/input.h"

#include <cctype>
#include <fstream>
#include <limits>
#include <tracy/Tracy.hpp>

namespace actoralign::input {

std::expected<SequenceStore, std::string> read_fasta(std::string_view path) {
  ZoneScopedN("input.read_fasta");
  ZoneText(path.data(), path.size());

  std::ifstream input(std::string(path), std::ios::binary);
  if (!input) {
    return std::unexpected("unable to open FASTA file: " + std::string(path));
  }

  input.seekg(0, std::ios::end);
  const std::streamoff file_size = input.tellg();
  if (file_size < 0 || static_cast<u64>(file_size) > std::numeric_limits<usize>::max() ||
      file_size > std::numeric_limits<std::streamsize>::max()) {
    return std::unexpected("unable to determine FASTA file size: " + std::string(path));
  }
  input.seekg(0);

  std::string file(static_cast<usize>(file_size), '\0');
  const std::streamsize requested = static_cast<std::streamsize>(file.size());
  {
    ZoneScopedN("input.read_file");
    ZoneValue(file.size());
    input.read(file.data(), requested);
  }
  if (input.gcount() != requested || input.bad()) {
    return std::unexpected("unable to read FASTA file: " + std::string(path));
  }

  SequenceStore store;
  store.bases.reserve(file.size());
  store.headers.reserve(file.size());

  {
    ZoneScopedN("input.parse_fasta");
    usize offset = 0;
    while (offset < file.size()) {
      if (file[offset] == '\r' || file[offset] == '\n') {
        ++offset;
        continue;
      }
      if (file[offset] != '>') {
        return std::unexpected("expected FASTA header at byte " + std::to_string(offset));
      }

      ++offset;
      const usize header_begin = offset;
      while (offset < file.size() && file[offset] != '\r' && file[offset] != '\n') {
        ++offset;
      }
      store.headers.insert(store.headers.end(), file.data() + header_begin, file.data() + offset);

      while (offset < file.size() && file[offset] != '>') {
        const unsigned char character = static_cast<unsigned char>(file[offset++]);
        if (std::isspace(character)) {
          continue;
        }
        const Base base = iupac_base(character);
        if (base.value == kInvalidBase) {
          return std::unexpected("invalid DNA base at byte " + std::to_string(offset - 1));
        }
        store.bases.push_back(base);
      }

      if (store.bases.size() > std::numeric_limits<u32>::max() ||
          store.headers.size() > std::numeric_limits<u32>::max() ||
          store.sequence_offsets.size() > std::numeric_limits<u32>::max()) {
        return std::unexpected("FASTA file exceeds SequenceStore capacity");
      }
      store.sequence_offsets.push_back(static_cast<u32>(store.bases.size()));
      store.header_offsets.push_back(static_cast<u32>(store.headers.size()));
    }
  }

  return store;
}

} // namespace actoralign::input
