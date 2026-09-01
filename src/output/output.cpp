#include <algorithm>
#include <cctype>
#include <string_view>
#include <tracy/Tracy.hpp>
#include <utility>
#include <variant>

#include "output/internal.h"

namespace actoralign::output {
namespace {

using Implementation =
    std::variant<SamWriter, PafWriter, PslWriter, BlastWriter, ExonerateWriter, EmbossWriter>;

std::string lower(std::string value) {
  std::transform(value.begin(), value.end(), value.begin(), [](unsigned char character) {
    return static_cast<char>(std::tolower(character));
  });
  return value;
}

} // namespace

struct Writer::State {
  State(Context writer_context, Implementation writer_implementation)
      : context(std::move(writer_context)),
        implementation(std::move(writer_implementation)) {}

  Context context;
  Implementation implementation;
  usize next_query = 0;
  bool finished = false;
};

Writer::Writer(std::unique_ptr<State> state) noexcept
    : state_(std::move(state)) {}
Writer::Writer(Writer &&) noexcept = default;
Writer &Writer::operator=(Writer &&) noexcept = default;
Writer::~Writer() = default;

std::expected<Format, std::string> resolve_format(const Config &config) {
  ZoneScopedN("output.resolve_format");
  if (config.path.empty()) {
    return std::unexpected("output path must not be empty");
  }
  if (config.format != Format::Automatic) {
    return config.format;
  }
  if (config.path == "-") {
    return std::unexpected("--output-format is required when writing to standard output");
  }
  const std::string path = lower(config.path);
  constexpr std::pair<std::string_view, Format> suffixes[]{
      {".sam", Format::Sam},
      {".bam", Format::Bam},
      {".cram", Format::Cram},
      {".paf", Format::Paf},
      {".psl", Format::Psl},
      {".blast.xml", Format::BlastXml},
      {".blastxml", Format::BlastXml},
      {".blast.json", Format::BlastJson},
      {".blastjson", Format::BlastJson},
      {".blast.txt", Format::BlastPairwise},
      {".blastpair", Format::BlastPairwise},
      {".blast6", Format::BlastTabular},
      {".tsv", Format::BlastTabular},
      {".cigar", Format::ExonerateCigar},
      {".vulgar", Format::ExonerateVulgar},
      {".emboss", Format::EmbossPair},
      {".pair", Format::EmbossPair},
  };
  for (const auto &[suffix, format] : suffixes) {
    if (path.ends_with(suffix)) {
      return format;
    }
  }
  return std::unexpected("unable to infer output format from path: " + config.path);
}

std::expected<Writer, std::string> open(Config config, Context context) {
  ZoneScopedN("output.open_writer");
  AA_ASSERT(!config.path.empty(), "output path must not be empty");
  AA_ASSERT(config.format != Format::Automatic, "output format must be resolved before opening");

  const auto make = [&](auto created) -> std::expected<Writer, std::string> {
    if (!created) {
      return std::unexpected(created.error());
    }
    return Writer(
        std::make_unique<Writer::State>(std::move(context), Implementation(std::move(*created))));
  };

  switch (config.format) {
  case Format::Sam:
  case Format::Bam:
  case Format::Cram:
    return make(open_sam(config, config.format, context));
  case Format::Paf:
    return make(open_paf(config));
  case Format::Psl:
    return make(open_psl(config));
  case Format::BlastPairwise:
  case Format::BlastTabular:
  case Format::BlastXml:
  case Format::BlastJson:
    return make(open_blast(config, config.format, context));
  case Format::ExonerateCigar:
  case Format::ExonerateVulgar:
    return make(open_exonerate(config, config.format));
  case Format::EmbossPair:
    return make(open_emboss(config));
  case Format::Automatic:
    break;
  }
  AA_UNREACHABLE("invalid output format");
}

std::expected<void, std::string> write(Writer &writer, const QueryResult &result) {
  ZoneScopedN("output.write_query");
  ZoneValue(result.alignments.size());
  AA_ASSERT(writer.state_ && !writer.state_->finished, "output writer is closed");
  AA_ASSERT(result.query.value == writer.state_->next_query,
            "query results must be written once in input order");
  AA_ASSERT(result.query.value < writer.state_->context.queries.size(),
            "query result contains an out-of-bounds sequence id");

  const auto written = std::visit(
      [&](auto &implementation) {
        return write(implementation, writer.state_->context, result);
      },
      writer.state_->implementation);
  if (written) {
    ++writer.state_->next_query;
  }
  return written;
}

std::expected<void, std::string> finish(Writer &writer) {
  ZoneScopedN("output.finish_writer");
  AA_ASSERT(writer.state_, "output writer has no state");
  if (writer.state_->finished) {
    return {};
  }
  AA_ASSERT(writer.state_->next_query == writer.state_->context.queries.size(),
            "output finished before every query was written");
  auto finished = std::visit(
      [](auto &implementation) {
        return finish(implementation);
      },
      writer.state_->implementation);
  if (finished) {
    writer.state_->finished = true;
  }
  return finished;
}

} // namespace actoralign::output
