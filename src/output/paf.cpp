#include <cctype>
#include <charconv>

#include "output/internal.h"

namespace actoralign::output {
namespace {

void append_u64(std::string &text, u64 value) {
  char buffer[24];
  const auto [end, error] = std::to_chars(buffer, buffer + sizeof(buffer), value);
  AA_ASSERT(error == std::errc{}, "integer conversion failed");
  text.append(buffer, end);
}

void append_i32(std::string &text, i32 value) {
  char buffer[16];
  const auto [end, error] = std::to_chars(buffer, buffer + sizeof(buffer), value);
  AA_ASSERT(error == std::errc{}, "integer conversion failed");
  text.append(buffer, end);
}

void append_name(std::string &text,
                 const SequenceStore &store,
                 SequenceId id,
                 std::string_view fallback) {
  const std::span<const char> header = store.header(id);
  usize length = 0;
  while (length < header.size() && !std::isspace(static_cast<unsigned char>(header[length]))) {
    ++length;
  }
  if (length != 0) {
    text.append(header.data(), length);
    return;
  }
  text.append(fallback);
  append_u64(text, id.value);
}

struct PafStats {
  u64 matches = 0;
  u64 length = 0;
  u64 edits = 0;
};

PafStats append_cigar(std::string &text, std::span<const CigarOp> cigar) {
  PafStats stats;
  for (const CigarOp op : cigar) {
    stats.length += op.length;
    append_u64(text, op.length);
    switch (op.kind) {
    case CigarKind::Match:
      stats.matches += op.length;
      text.push_back('=');
      break;
    case CigarKind::Mismatch:
      stats.edits += op.length;
      text.push_back('X');
      break;
    case CigarKind::Insertion:
      stats.edits += op.length;
      text.push_back('I');
      break;
    case CigarKind::Deletion:
      stats.edits += op.length;
      text.push_back('D');
      break;
    }
  }
  return stats;
}

} // namespace

std::expected<PafWriter, std::string> open_paf(const Config &config) {
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  return PafWriter{.output = std::move(*output)};
}

std::expected<void, std::string> write(PafWriter &writer,
                                       const Context &context,
                                       SequenceId query_id,
                                       const AlignmentResult &result) {
  return write(writer, encode_paf(context, query_id, result));
}

std::string encode_paf(const Context &context, SequenceId query_id, const AlignmentResult &result) {
  std::string encoded;
  encoded.reserve(result.alignments.size() * 128 + result.cigar_ops.size() * 3);
  const std::string query_name = sequence_name(context.queries, query_id, "query_");
  const usize query_length = context.queries.sequence(query_id).size();
  std::string cigar_text;
  for (const TargetAlignment &target : result.alignments) {
    const auto cigar = cigar_for(result, target.alignment);
    cigar_text.clear();
    cigar_text.reserve(cigar.size() * 3);
    const PafStats stats = append_cigar(cigar_text, cigar);
    encoded.append(query_name);
    encoded.push_back('\t');
    append_u64(encoded, query_length);
    encoded.push_back('\t');
    append_u64(encoded, target.alignment.query_begin);
    encoded.push_back('\t');
    append_u64(encoded, target.alignment.query_end);
    encoded.append("\t+\t");
    append_name(encoded, context.targets, target.target, "target_");
    encoded.push_back('\t');
    append_u64(encoded, context.targets.sequence(target.target).size());
    encoded.push_back('\t');
    append_u64(encoded, target.alignment.target_begin);
    encoded.push_back('\t');
    append_u64(encoded, target.alignment.target_end);
    encoded.push_back('\t');
    append_u64(encoded, stats.matches);
    encoded.push_back('\t');
    append_u64(encoded, stats.length);
    encoded.append("\t255\tAS:i:");
    append_i32(encoded, target.alignment.score);
    encoded.append("\tNM:i:");
    append_u64(encoded, stats.edits);
    encoded.append("\tcg:Z:");
    encoded.append(cigar_text);
    encoded.push_back('\n');
  }
  return encoded;
}

std::expected<void, std::string> write(PafWriter &writer, std::string_view encoded) {
  text_stream(writer.output).write(encoded.data(), static_cast<std::streamsize>(encoded.size()));
  if (!text_stream(writer.output)) {
    return std::unexpected("unable to write PAF output");
  }
  return {};
}

std::expected<void, std::string> finish(PafWriter &writer) {
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
