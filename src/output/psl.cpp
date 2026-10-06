#include "output/internal.h"

namespace actoralign::output {

std::expected<PslWriter, std::string> open_psl(const Config &config) {
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  return PslWriter{.output = std::move(*output)};
}

std::expected<void, std::string> write(PslWriter &writer,
                                       const Context &context,
                                       SequenceId query_id,
                                       const AlignmentResult &result) {
  for (const TargetAlignment &target : result.alignments) {
    const auto cigar = cigar_for(result, target.alignment);
    const auto stats = alignment_stats(target.alignment, cigar);
    const std::vector<AlignmentBlock> blocks = alignment_blocks(target.alignment, cigar);
    text_stream(writer.output) << stats.matches << '\t' << stats.mismatches << "\t0\t0\t"
                               << stats.target_gap_opens << '\t' << stats.target_gap_bases << '\t'
                               << stats.query_gap_opens << '\t' << stats.query_gap_bases << "\t+\t"
                               << sequence_name(context.queries, query_id, "query_") << '\t'
                               << context.queries.sequence(query_id).size() << '\t'
                               << target.alignment.query_begin << '\t' << target.alignment.query_end
                               << '\t' << sequence_name(context.targets, target.target, "target_")
                               << '\t' << context.targets.sequence(target.target).size() << '\t'
                               << target.alignment.target_begin << '\t'
                               << target.alignment.target_end << '\t' << blocks.size() << '\t';
    for (const AlignmentBlock block : blocks) {
      text_stream(writer.output) << block.size << ',';
    }
    text_stream(writer.output) << '\t';
    for (const AlignmentBlock block : blocks) {
      text_stream(writer.output) << block.query_begin << ',';
    }
    text_stream(writer.output) << '\t';
    for (const AlignmentBlock block : blocks) {
      text_stream(writer.output) << block.target_begin << ',';
    }
    text_stream(writer.output) << '\n';
  }
  if (!text_stream(writer.output)) {
    return std::unexpected("unable to write PSL output");
  }
  return {};
}

std::expected<void, std::string> finish(PslWriter &writer) {
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
