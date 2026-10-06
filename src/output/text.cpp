#include <cctype>
#include <charconv>
#include <iostream>

#include "output/internal.h"

namespace actoralign::output {

std::expected<TextFile, std::string> open_text_file(std::string path) {
  TextFile result;
  result.path = std::move(path);
  if (result.path == "-") {
    result.standard_output = true;
    return result;
  }
  result.file.open(result.path, std::ios::binary);
  if (!result.file) {
    return std::unexpected("unable to open output file: " + result.path);
  }
  return result;
}

std::ostream &text_stream(TextFile &file) noexcept {
  return file.standard_output ? std::cout : file.file;
}

std::expected<void, std::string> finish_text_file(TextFile &file) {
  std::ostream &output = text_stream(file);
  output.flush();
  if (!output) {
    return std::unexpected("unable to finish output file: " + file.path);
  }
  return {};
}

std::string sequence_name(const SequenceStore &store, SequenceId id, std::string_view fallback) {
  const std::span<const char> header = store.header(id);
  usize length = 0;
  while (length < header.size() && !std::isspace(static_cast<unsigned char>(header[length]))) {
    ++length;
  }
  if (length != 0) {
    return std::string(header.data(), length);
  }
  return std::string(fallback) + std::to_string(id.value);
}

std::string sequence_description(const SequenceStore &store,
                                 SequenceId id,
                                 std::string_view fallback) {
  const std::span<const char> header = store.header(id);
  if (!header.empty()) {
    return std::string(header.data(), header.size());
  }
  return std::string(fallback) + std::to_string(id.value);
}

char base_character(Base base) {
  const char character = iupac_character(base);
  AA_ASSERT(character != '\0', "invalid encoded DNA base");
  return character;
}

std::span<const CigarOp> cigar_for(const AlignmentResult &result, const Alignment &alignment) {
  AA_ASSERT(alignment.cigar_offset <= result.cigar_ops.size() &&
                alignment.cigar_count <= result.cigar_ops.size() - alignment.cigar_offset,
            "alignment CIGAR range is out of bounds");
  return std::span<const CigarOp>(result.cigar_ops)
      .subspan(alignment.cigar_offset, alignment.cigar_count);
}

AlignmentStats alignment_stats(const Alignment &alignment, std::span<const CigarOp> cigar) {
  AlignmentStats stats;
  u64 query_bases = 0;
  u64 target_bases = 0;
  for (const CigarOp op : cigar) {
    AA_ASSERT(op.length != 0, "alignment CIGAR contains a zero-length operation");
    stats.length += op.length;
    switch (op.kind) {
    case CigarKind::Match:
      stats.matches += op.length;
      query_bases += op.length;
      target_bases += op.length;
      break;
    case CigarKind::Mismatch:
      stats.mismatches += op.length;
      stats.edits += op.length;
      query_bases += op.length;
      target_bases += op.length;
      break;
    case CigarKind::Insertion:
      ++stats.gap_opens;
      ++stats.target_gap_opens;
      stats.target_gap_bases += op.length;
      stats.edits += op.length;
      query_bases += op.length;
      break;
    case CigarKind::Deletion:
      ++stats.gap_opens;
      ++stats.query_gap_opens;
      stats.query_gap_bases += op.length;
      stats.edits += op.length;
      target_bases += op.length;
      break;
    }
  }
  AA_ASSERT(alignment.query_end >= alignment.query_begin &&
                alignment.target_end >= alignment.target_begin &&
                query_bases == alignment.query_end - alignment.query_begin &&
                target_bases == alignment.target_end - alignment.target_begin,
            "alignment CIGAR does not match its coordinates");
  return stats;
}

AlignedText aligned_text(SequenceView query,
                         SequenceView target,
                         const Alignment &alignment,
                         std::span<const CigarOp> cigar) {
  AlignedText text;
  usize query_position = alignment.query_begin;
  usize target_position = alignment.target_begin;
  const auto stats = alignment_stats(alignment, cigar);
  text.query.reserve(stats.length);
  text.target.reserve(stats.length);
  text.middle.reserve(stats.length);
  for (const CigarOp op : cigar) {
    for (u32 index = 0; index < op.length; ++index) {
      switch (op.kind) {
      case CigarKind::Match:
        text.query.push_back(base_character(query[query_position++]));
        text.target.push_back(base_character(target[target_position++]));
        text.middle.push_back('|');
        break;
      case CigarKind::Mismatch:
        text.query.push_back(base_character(query[query_position++]));
        text.target.push_back(base_character(target[target_position++]));
        text.middle.push_back(' ');
        break;
      case CigarKind::Insertion:
        text.query.push_back(base_character(query[query_position++]));
        text.target.push_back('-');
        text.middle.push_back(' ');
        break;
      case CigarKind::Deletion:
        text.query.push_back('-');
        text.target.push_back(base_character(target[target_position++]));
        text.middle.push_back(' ');
        break;
      }
    }
  }
  return text;
}

std::vector<AlignmentBlock> alignment_blocks(const Alignment &alignment,
                                             std::span<const CigarOp> cigar) {
  std::vector<AlignmentBlock> blocks;
  u32 query_position = alignment.query_begin;
  u32 target_position = alignment.target_begin;
  for (const CigarOp op : cigar) {
    if (op.kind == CigarKind::Match || op.kind == CigarKind::Mismatch) {
      if (!blocks.empty() && blocks.back().query_begin + blocks.back().size == query_position &&
          blocks.back().target_begin + blocks.back().size == target_position) {
        blocks.back().size += op.length;
      } else {
        blocks.push_back({op.length, query_position, target_position});
      }
      query_position += op.length;
      target_position += op.length;
    } else if (op.kind == CigarKind::Insertion) {
      query_position += op.length;
    } else {
      target_position += op.length;
    }
  }
  return blocks;
}

std::string cigar_text(std::span<const CigarOp> cigar, bool extended) {
  std::string result;
  result.reserve(cigar.size() * 3);
  for (const CigarOp op : cigar) {
    char length[16];
    const auto [end, error] = std::to_chars(length, length + sizeof(length), op.length);
    AA_ASSERT(error == std::errc{}, "integer conversion failed");
    result.append(length, end);
    switch (op.kind) {
    case CigarKind::Match:
      result.push_back(extended ? '=' : 'M');
      break;
    case CigarKind::Mismatch:
      result.push_back(extended ? 'X' : 'M');
      break;
    case CigarKind::Insertion:
      result.push_back('I');
      break;
    case CigarKind::Deletion:
      result.push_back('D');
      break;
    }
  }
  return result;
}

} // namespace actoralign::output
