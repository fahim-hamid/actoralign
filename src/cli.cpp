#include <CLI/CLI.hpp>
#include <limits>
#include <map>
#include <optional>
#include <print>
#include <string>
#include <tracy/Tracy.hpp>

#include "input/input.h"
#include "os/os.h"
#include "output/output.h"
#include "runtime/runtime.h"

int main(int argc, char **argv) {
  using namespace actoralign;

  TracySetProgramName("actoralign");
#if defined(TRACY_ENABLE)
  tracy::SetThreadName("main");
#endif

  CLI::App app{"Pairwise sequence alignment"};
  std::string target_fasta;
  std::string query_fasta;
  std::string output_path;
  AlignmentKernel kernel = AlignmentKernel::Automatic;
  output::Format output_format = output::Format::Automatic;
  usize max_batch_size = 16;
  i32 score_threshold = 0;
  i32 match_score = 2;
  i32 mismatch_score = -1;
  i32 gap_score = -2;
  std::optional<i32> gap_open_score;
  std::optional<i32> gap_extend_score;
  usize threads = os::processor_count();

  app.add_option("--target", target_fasta, "Target FASTA file")
      ->required()
      ->check(CLI::ExistingFile);
  app.add_option("--query", query_fasta, "Query FASTA file")->required()->check(CLI::ExistingFile);
  app.add_option("-o,--output", output_path, "Output file, or - for standard output")->required();
  app.add_option("--max-batch-size", max_batch_size, "Maximum pairs per batch")
      ->check(CLI::PositiveNumber)
      ->capture_default_str();
  app.add_option("--threads", threads, "Compute worker threads")
      ->check(CLI::PositiveNumber)
      ->capture_default_str();
  const std::map<std::string, AlignmentKernel> kernels{
      {"automatic", AlignmentKernel::Automatic},
      {"scalar", AlignmentKernel::Scalar},
      {"striped", AlignmentKernel::Striped},
      {"scan", AlignmentKernel::Scan},
      {"antidiagonal", AlignmentKernel::Antidiagonal},
      {"interseq", AlignmentKernel::Interseq},
  };
  app.add_option("--kernel", kernel, "Alignment scoring kernel")
      ->transform(CLI::CheckedTransformer(kernels))
      ->default_str("automatic");
  app.add_option("--score-threshold", score_threshold, "Minimum score to traceback (inclusive)")
      ->capture_default_str();
  const auto score_range = CLI::Range(static_cast<i32>(std::numeric_limits<i8>::min()),
                                      static_cast<i32>(std::numeric_limits<i8>::max()));
  const auto gap_range =
      CLI::Range(static_cast<i32>(std::numeric_limits<i8>::min()), static_cast<i32>(0));
  app.add_option("--match", match_score, "Match score")->check(score_range)->capture_default_str();
  app.add_option("--mismatch", mismatch_score, "Mismatch score")
      ->check(score_range)
      ->capture_default_str();
  auto *gap_option = app.add_option("--gap", gap_score, "Linear gap score")
                         ->check(gap_range)
                         ->capture_default_str();
  auto *gap_open_option =
      app.add_option("--gap-open", gap_open_score, "Score for opening a gap")->check(gap_range);
  auto *gap_extend_option =
      app.add_option("--gap-extend", gap_extend_score, "Score for extending a gap")
          ->check(gap_range);
  gap_option->excludes(gap_open_option)->excludes(gap_extend_option);
  gap_open_option->needs(gap_extend_option);
  gap_extend_option->needs(gap_open_option);
  const std::map<std::string, output::Format> output_formats{
      {"auto", output::Format::Automatic},
      {"sam", output::Format::Sam},
      {"bam", output::Format::Bam},
      {"cram", output::Format::Cram},
      {"paf", output::Format::Paf},
      {"psl", output::Format::Psl},
      {"blast-pairwise", output::Format::BlastPairwise},
      {"blast-tabular", output::Format::BlastTabular},
      {"blast-xml", output::Format::BlastXml},
      {"blast-json", output::Format::BlastJson},
      {"exonerate-cigar", output::Format::ExonerateCigar},
      {"exonerate-vulgar", output::Format::ExonerateVulgar},
      {"emboss-pair", output::Format::EmbossPair},
  };
  app.add_option("--output-format", output_format, "Output format")
      ->transform(CLI::CheckedTransformer(output_formats))
      ->default_str("auto");
  CLI11_PARSE(app, argc, argv);

  ZoneScopedN("run");
  TracyPlotConfig("actoralign.batch.cells", tracy::PlotFormatType::Number, false, false, 0x3B82F6);
  TracyPlotConfig("actoralign.batch.pairs", tracy::PlotFormatType::Number, false, false, 0x65C466);
  TracyPlotConfig(
      "actoralign.batch.alignments", tracy::PlotFormatType::Number, false, false, 0xF6C445);
  TracyPlotConfig(
      "actoralign.batch.cigar_ops", tracy::PlotFormatType::Number, false, false, 0xE98B4B);
  TracyPlotConfig(
      "actoralign.batch.traceback_failures", tracy::PlotFormatType::Number, false, false, 0xE44C4C);
  TracyPlotConfig(
      "actoralign.traceback.band", tracy::PlotFormatType::Number, false, false, 0xA66DD4);

  auto queries = [&] {
    ZoneScopedN("input.query");
    return input::read_fasta(query_fasta);
  }();
  auto targets = [&] {
    ZoneScopedN("input.target");
    return input::read_fasta(target_fasta);
  }();
  if (!queries || !targets) {
    const std::string &error = !queries ? queries.error() : targets.error();
    std::print(stderr, "error: {}\n", error);
    return 1;
  }

  const i8 match = static_cast<i8>(match_score);
  const i8 mismatch = static_cast<i8>(mismatch_score);
  const i8 gap_open =
      gap_open_score ? static_cast<i8>(*gap_open_score) : static_cast<i8>(gap_score);
  const i8 gap_extend =
      gap_extend_score ? static_cast<i8>(*gap_extend_score) : static_cast<i8>(gap_score);
  const ScoreScheme scoring{match, mismatch, gap_open, gap_extend};

  const AlignConfig align_config{
      .mode = AlignmentMode::Local,
      .kernel = kernel,
      .score_threshold = score_threshold,
  };
  output::Config output_config{.path = output_path, .format = output_format};
  const auto resolved_format = output::resolve_format(output_config);
  if (!resolved_format) {
    std::print(stderr, "error: {}\n", resolved_format.error());
    return 1;
  }
  output_config.format = *resolved_format;
  auto writer = [&] {
    ZoneScopedN("output.open");
    return output::open(std::move(output_config),
                        {
                            .queries = *queries,
                            .targets = *targets,
                            .scoring = scoring,
                            .mode = align_config.mode,
                            .target_fasta_path = target_fasta,
                        });
  }();
  if (!writer) {
    std::print(stderr, "error: {}\n", writer.error());
    return 1;
  }
  const auto aligned = runtime::align_to(*queries,
                                         *targets,
                                         scoring,
                                         align_config,
                                         {.threads = threads, .max_batch_size = max_batch_size},
                                         std::move(*writer));
  if (!aligned) {
    std::print(stderr, "error: {}\n", aligned.error());
    return 1;
  }
}
