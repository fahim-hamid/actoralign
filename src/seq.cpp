#include "seq.h"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <limits>

namespace actoralign {

std::string seq_name(const SeqStore &store, SeqId id, std::string_view fallback) {
  const std::string_view header = seq_header(store, id);
  const usize end = std::min(header.find_first_of(" \t"), header.size());
  if (end != 0)
    return std::string(header.substr(0, end));
  return std::format("{}{}", fallback, id.value);
}

std::string seq_description(const SeqStore &store, SeqId id, std::string_view fallback) {
  const std::string_view header = seq_header(store, id);
  if (!header.empty())
    return std::string(header);
  return std::format("{}{}", fallback, id.value);
}

bool fasta_parse(std::string_view text, SeqStore &store, std::string &error) {
  store = {};
  store.bases.reserve(text.size());
  usize offset = 0;
  while (offset < text.size()) {
    if (text[offset] == '\r' || text[offset] == '\n') {
      ++offset;
      continue;
    }
    if (text[offset] != '>') {
      error = std::format("expected FASTA header at byte {}", offset);
      return false;
    }
    ++offset;
    const usize header_begin = offset;
    while (offset < text.size() && text[offset] != '\r' && text[offset] != '\n')
      ++offset;
    store.headers.insert(store.headers.end(), text.data() + header_begin, text.data() + offset);

    const usize seq_begin = store.bases.size();
    while (offset < text.size() && text[offset] != '>') {
      const auto character = static_cast<unsigned char>(text[offset++]);
      if (std::isspace(character))
        continue;
      const Base base = base_from_char(character);
      if (base.value == BASE_INVALID) {
        error = std::format("invalid DNA base at byte {}", offset - 1);
        return false;
      }
      store.bases.push_back(base);
    }

    const usize record = seq_count(store) + 1;
    const usize length = store.bases.size() - seq_begin;
    if (length == 0) {
      error = std::format("sequence {} is empty", record);
      return false;
    }
    if (length > MAX_SEQ_LEN) {
      error = std::format("sequence {} exceeds {} bases", record, MAX_SEQ_LEN);
      return false;
    }
    if (record > MAX_SEQ_COUNT || store.bases.size() > std::numeric_limits<u32>::max() ||
        store.headers.size() > std::numeric_limits<u32>::max()) {
      error = "FASTA file exceeds the supported size";
      return false;
    }
    store.seq_offsets.push_back(static_cast<u32>(store.bases.size()));
    store.header_offsets.push_back(static_cast<u32>(store.headers.size()));
  }
  if (seq_count(store) == 0) {
    error = "FASTA file contains no sequences";
    return false;
  }
  return true;
}

SeqStore fasta_load(std::string_view path) {
  std::ifstream input(std::string(path), std::ios::binary);
  if (!input)
    fatal("unable to open FASTA file: {}", path);
  input.seekg(0, std::ios::end);
  const std::streamoff size = input.tellg();
  input.seekg(0);
  std::string text(static_cast<usize>(size), '\0');
  input.read(text.data(), size);
  if (input.gcount() != size || input.bad())
    fatal("unable to read FASTA file: {}", path);
  SeqStore store;
  std::string error;
  if (!fasta_parse(text, store, error))
    fatal("{}: {}", path, error);
  return store;
}

const char *scoring_validate(Scoring scoring) {
  if (scoring.match <= 0)
    return "match score must be positive";
  if (scoring.mismatch >= 0)
    return "mismatch score must be negative";
  if (scoring.gap_extend >= 0)
    return "gap extension score must be negative";
  if (scoring.gap_open > scoring.gap_extend)
    return "gap open score must not exceed the gap extension score";
  return nullptr;
}

} // namespace actoralign
