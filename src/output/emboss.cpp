#include <algorithm>
#include <iomanip>

#include "output/internal.h"

namespace actoralign::output {
namespace {

usize consumed(std::string_view text) {
  return static_cast<usize>(std::count_if(text.begin(), text.end(), [](char value) {
    return value != '-';
  }));
}

} // namespace

std::expected<EmbossWriter, std::string> open_emboss(const Config &config) {
  AA_ASSERT(config.line_width != 0, "EMBOSS line width must be greater than zero");
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  return EmbossWriter{.output = std::move(*output), .line_width = config.line_width};
}

std::expected<void, std::string> write(EmbossWriter &writer,
                                       const Context &context,
                                       SequenceId query_id,
                                       const AlignmentResult &result) {
  const std::string query_name = sequence_name(context.queries, query_id, "query_");
  for (const TargetAlignment &target : result.alignments) {
    const Alignment &alignment = target.alignment;
    const auto cigar = cigar_for(result, alignment);
    const auto stats = alignment_stats(alignment, cigar);
    const auto text = aligned_text(context.queries.sequence(query_id),
                                   context.targets.sequence(target.target),
                                   alignment,
                                   cigar);
    const std::string target_name = sequence_name(context.targets, target.target, "target_");
    const double identity =
        stats.length == 0 ? 0.0 : 100.0 * stats.matches / static_cast<double>(stats.length);
    const u64 gaps = stats.query_gap_bases + stats.target_gap_bases;
    const double gap_percent =
        stats.length == 0 ? 0.0 : 100.0 * gaps / static_cast<double>(stats.length);

    auto &out = text_stream(writer.output);
    out << "########################################\n"
        << "# Program: actoralign\n"
        << "# Aligned_sequences: 2\n"
        << "# 1: " << query_name << "\n"
        << "# 2: " << target_name << "\n"
        << "# Matrix: DNA\n"
        << "# Gap_penalty: " << static_cast<int>(-context.scoring.gap_open) << "\n"
        << "# Extend_penalty: " << static_cast<int>(-context.scoring.gap_extend) << "\n"
        << "# Length: " << stats.length << "\n"
        << "# Identity: " << stats.matches << '/' << stats.length << " (" << std::fixed
        << std::setprecision(1) << identity << "%)\n"
        << "# Gaps: " << gaps << '/' << stats.length << " (" << gap_percent << "%)\n"
        << "# Score: " << alignment.score << "\n"
        << "########################################\n\n";

    usize query_position = alignment.query_begin;
    usize target_position = alignment.target_begin;
    for (usize offset = 0; offset < text.query.size(); offset += writer.line_width) {
      const usize width = std::min(writer.line_width, text.query.size() - offset);
      const std::string_view query_line(text.query.data() + offset, width);
      const std::string_view target_line(text.target.data() + offset, width);
      const usize query_start = query_position + 1;
      const usize target_start = target_position + 1;
      query_position += consumed(query_line);
      target_position += consumed(target_line);
      out << std::left << std::setw(16) << query_name << std::right << std::setw(8) << query_start
          << ' ' << query_line << ' ' << query_position << '\n'
          << std::string(25, ' ') << std::string_view(text.middle.data() + offset, width) << '\n'
          << std::left << std::setw(16) << target_name << std::right << std::setw(8) << target_start
          << ' ' << target_line << ' ' << target_position << "\n\n";
    }
    out << "#---------------------------------------\n";
  }
  if (!text_stream(writer.output)) {
    return std::unexpected("unable to write EMBOSS output");
  }
  return {};
}

std::expected<void, std::string> finish(EmbossWriter &writer) {
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
