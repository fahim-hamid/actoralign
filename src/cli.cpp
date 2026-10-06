#include <CLI/CLI.hpp>
#include <limits>
#include <map>
#include <optional>
#include <print>
#include <string>

#include "input/input.h"
#include "instrument.h"
#include "os/os.h"
#include "output/output.h"
#include "runtime/runtime.h"

int main(int argc, char **argv) {
  using namespace actoralign;

  instrument::init();
  AA_TIME(Run);

  CLI::App app{"Pairwise sequence alignment"};
  std::string target_fasta;
  std::string query_fasta;
  std::string output_path;
  AlignmentKernel kernel = AlignmentKernel::Automatic;
  output::Format output_format = output::Format::Automatic;
  usize max_batch_size = 0;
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
  app.add_option(
         "--max-batch-size", max_batch_size, "Maximum pairs per batch; 0 selects automatically")
      ->check(CLI::NonNegativeNumber)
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

  const auto run = [&]() -> std::expected<void, std::string> {
    const ScoreScheme scoring{static_cast<i8>(match_score),
                              static_cast<i8>(mismatch_score),
                              static_cast<i8>(gap_open_score.value_or(gap_score)),
                              static_cast<i8>(gap_extend_score.value_or(gap_score))};
    const AlignConfig align_config{
        .mode = AlignmentMode::Local, .kernel = kernel, .score_threshold = score_threshold};
    output::Config output_config{.path = output_path, .format = output_format};
    const auto format = output::resolve_format(output_config);
    if (!format) {
      return std::unexpected(format.error());
    }
    output_config.format = *format;

    SequenceStore queries, targets;
    for (const auto &[path, store] :
         {std::pair{query_fasta, &queries}, std::pair{target_fasta, &targets}}) {
      auto file = input::read_file(path);
      if (!file) {
        return std::unexpected(file.error());
      }
      auto parsed = input::parse_fasta(*file);
      if (!parsed) {
        return std::unexpected(path + ": " + parsed.error());
      }
      *store = std::move(*parsed);
    }

    auto writer = output::open(std::move(output_config),
                               {.queries = queries,
                                .targets = targets,
                                .scoring = scoring,
                                .mode = align_config.mode,
                                .target_fasta_path = target_fasta});
    if (!writer) {
      return std::unexpected(writer.error());
    }
    return runtime::align_to(queries,
                             targets,
                             scoring,
                             align_config,
                             {.threads = threads, .max_batch_size = max_batch_size},
                             std::move(*writer));
  };
  if (auto result = run(); !result) {
    std::print(stderr, "error: {}\n", result.error());
    return 1;
  }
}
