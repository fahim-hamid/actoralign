#include "output/internal.h"

namespace actoralign::output {

std::expected<ExonerateWriter, std::string> open_exonerate(const Config &config, Format format) {
  auto output = open_text_file(config.path);
  if (!output) {
    return std::unexpected(output.error());
  }
  return ExonerateWriter{.output = std::move(*output), .format = format};
}

std::expected<void, std::string> write(ExonerateWriter &writer,
                                       const Context &context,
                                       SequenceId query_id,
                                       const AlignmentResult &result) {
  for (const TargetAlignment &target : result.alignments) {
    const Alignment &alignment = target.alignment;
    const auto cigar = cigar_for(result, alignment);
    text_stream(writer.output) << (writer.format == Format::ExonerateCigar ? "cigar:" : "vulgar:")
                               << ' ' << sequence_name(context.queries, query_id, "query_") << ' '
                               << alignment.query_begin << ' ' << alignment.query_end << " + "
                               << sequence_name(context.targets, target.target, "target_") << ' '
                               << alignment.target_begin << ' ' << alignment.target_end << " + "
                               << alignment.score;
    for (const CigarOp op : cigar) {
      if (writer.format == Format::ExonerateCigar) {
        const char kind = op.kind == CigarKind::Insertion  ? 'I'
                          : op.kind == CigarKind::Deletion ? 'D'
                                                           : 'M';
        text_stream(writer.output) << ' ' << kind << ' ' << op.length;
      } else if (op.kind == CigarKind::Insertion) {
        text_stream(writer.output) << " G " << op.length << " 0";
      } else if (op.kind == CigarKind::Deletion) {
        text_stream(writer.output) << " G 0 " << op.length;
      } else {
        text_stream(writer.output) << " M " << op.length << ' ' << op.length;
      }
    }
    text_stream(writer.output) << '\n';
  }
  if (!text_stream(writer.output)) {
    return std::unexpected("unable to write Exonerate output");
  }
  return {};
}

std::expected<void, std::string> finish(ExonerateWriter &writer) {
  return finish_text_file(writer.output);
}

} // namespace actoralign::output
