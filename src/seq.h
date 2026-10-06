#pragma once

#include <string>
#include <string_view>
#include <vector>

#include "base.h"

namespace actoralign {

constexpr u8 BASE_MASK = 0x0f;
constexpr u8 BASE_INVALID = 0xff;
constexpr usize MAX_SEQ_LEN = (usize{1} << 22) - 1;
constexpr usize MAX_SEQ_COUNT = (usize{1} << 31) - 1;

// IUPAC code as a 4-bit set over {A, C, G, T}; N is the empty set.
struct Base {
  u8 value;
};

using Seq = std::span<const Base>;
using Seqs = std::span<const Seq>;

struct SeqId {
  u32 value;
};

struct SeqStore {
  std::vector<Base> bases;
  std::vector<char> headers;
  std::vector<u32> seq_offsets{0};
  std::vector<u32> header_offsets{0};
};

struct Scoring {
  i8 match;
  i8 mismatch;
  i8 gap_open;
  i8 gap_extend;
};

constexpr Base base_from_char(unsigned char character) {
  switch (character | 0x20) {
  case 'a':
    return {0x1};
  case 'c':
    return {0x2};
  case 'm':
    return {0x3};
  case 'g':
    return {0x4};
  case 'r':
    return {0x5};
  case 's':
    return {0x6};
  case 'v':
    return {0x7};
  case 't':
  case 'u':
    return {0x8};
  case 'w':
    return {0x9};
  case 'y':
    return {0xa};
  case 'h':
    return {0xb};
  case 'k':
    return {0xc};
  case 'd':
    return {0xd};
  case 'b':
    return {0xe};
  case 'n':
    return {0};
  default:
    return {BASE_INVALID};
  }
}

constexpr char base_to_char(Base base) {
  constexpr char characters[] = "NACMGRSVTWYHKDB";
  return characters[base.value];
}

constexpr bool base_compatible(Base lhs, Base rhs) {
  return (lhs.value & rhs.value & BASE_MASK) != 0;
}

constexpr bool base_identical(Base lhs, Base rhs) {
  return lhs.value != 0 && lhs.value == rhs.value;
}

inline usize seq_count(const SeqStore &store) {
  return store.seq_offsets.size() - 1;
}

inline Seq seq_get(const SeqStore &store, SeqId id) {
  const usize begin = store.seq_offsets[id.value];
  return Seq(store.bases).subspan(begin, store.seq_offsets[id.value + 1] - begin);
}

inline std::string_view seq_header(const SeqStore &store, SeqId id) {
  const usize begin = store.header_offsets[id.value];
  return {store.headers.data() + begin, store.header_offsets[id.value + 1] - begin};
}

std::string seq_name(const SeqStore &store, SeqId id, std::string_view fallback);
std::string seq_description(const SeqStore &store, SeqId id, std::string_view fallback);

// Parses one FASTA text. Returns false and fills error on invalid input.
bool fasta_parse(std::string_view text, SeqStore &store, std::string &error);
SeqStore fasta_load(std::string_view path);

// Returns nullptr when the scheme is accepted, else the reason.
const char *scoring_validate(Scoring scoring);

} // namespace actoralign
