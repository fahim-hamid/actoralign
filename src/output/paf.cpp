#include "output/internal.h"

namespace actoralign::output {

std::expected<PafWriter, std::string> open_paf(const Config &config) {
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  return PafWriter{.output = std::move(*output)};
}

std::expected<void, std::string> write(PafWriter &writer,
                                       const Context &context,
                                       const QueryResult &result) {
  for (const TargetAlignment &target : result.alignments) {
    const auto cigar = cigar_for(result, target.alignment);
    const auto stats = alignment_stats(target.alignment, cigar);
    text_stream(writer.output) << sequence_name(context.queries, result.query, "query_") << '\t'
                               << context.queries.sequence(result.query).size() << '\t'
                               << target.alignment.query_begin << '\t' << target.alignment.query_end
                               << "\t+\t"
                               << sequence_name(context.targets, target.target, "target_") << '\t'
                               << context.targets.sequence(target.target).size() << '\t'
                               << target.alignment.target_begin << '\t'
                               << target.alignment.target_end << '\t' << stats.matches << '\t'
                               << stats.length << "\t255\tAS:i:" << target.alignment.score
                               << "\tNM:i:" << stats.edits << "\tcg:Z:" << cigar_text(cigar)
                               << '\n';
  }
  if (!text_stream(writer.output)) {
    return std::unexpected("unable to write PAF output");
  }
  return {};
}

std::expected<void, std::string> finish(PafWriter &writer) {
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
