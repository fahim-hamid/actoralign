#include <CLI/CLI.hpp>
#include <limits>
#include <optional>
#include <print>
#include <string>
#include <string_view>

#include "align.h"
#include "output.h"

namespace actoralign {
namespace {

[[nodiscard]] AlignmentKernel parse_kernel(std::string_view name) {
  if (name == "automatic") {
    return AlignmentKernel::Automatic;
  }
  if (name == "scalar") {
    return AlignmentKernel::Scalar;
  }
  if (name == "striped") {
    return AlignmentKernel::Striped;
  }
  if (name == "scan") {
    return AlignmentKernel::Scan;
  }
  if (name == "antidiagonal") {
    return AlignmentKernel::Antidiagonal;
  }
  if (name == "interseq") {
    return AlignmentKernel::Interseq;
  }

  AA_UNREACHABLE("invalid alignment kernel: {}", name);
}

[[nodiscard]] OutputFormat parse_output_format(std::string_view name) {
  if (name == "auto") {
    return OutputFormat::Automatic;
  }
  if (name == "sam") {
    return OutputFormat::Sam;
  }
  if (name == "bam") {
    return OutputFormat::Bam;
  }
  if (name == "cram") {
    return OutputFormat::Cram;
  }
  if (name == "blast6") {
    return OutputFormat::Blast6;
  }
  if (name == "blast7") {
    return OutputFormat::Blast7;
  }

  AA_UNREACHABLE("invalid output format: {}", name);
}

} // namespace
} // namespace actoralign

int main(int argc, char **argv) {
  using namespace actoralign;

  CLI::App app{"Pairwise sequence alignment"};
  std::string target_fasta;
  std::string query_fasta;
  std::string output_path;
  std::string kernel_name = "automatic";
  std::string output_format_name = "auto";
  usize max_batch_size = 16;
  i32 score_threshold = 0;
  i32 match_score = 2;
  i32 mismatch_score = -1;
  i32 gap_score = -2;
  std::optional<i32> gap_open_score;
  std::optional<i32> gap_extend_score;

  app.add_option("--target", target_fasta, "Target FASTA file")
      ->required()
      ->check(CLI::ExistingFile);
  app.add_option("--query", query_fasta, "Query FASTA file")->required()->check(CLI::ExistingFile);
  app.add_option("-o,--output", output_path, "Output file, or - for standard output")->required();
  app.add_option("--max-batch-size", max_batch_size, "Maximum pairs per batch")
      ->check(CLI::PositiveNumber)
      ->capture_default_str();
  app.add_option("--kernel", kernel_name, "Alignment scoring kernel")
      ->check(CLI::IsMember({"automatic", "scalar", "striped", "scan", "antidiagonal", "interseq"}))
      ->capture_default_str();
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
  app.add_option("--output-format", output_format_name, "Output format")
      ->check(CLI::IsMember({"auto", "sam", "bam", "cram", "blast6", "blast7"}))
      ->capture_default_str();
  CLI11_PARSE(app, argc, argv);

  auto queries = SequenceStore::from_fasta(query_fasta);
  auto targets = SequenceStore::from_fasta(target_fasta);
  if (!queries || !targets) {
    const std::string &error = !queries ? queries.error() : targets.error();
    std::print(stderr, "error: {}\n", error);
    return 1;
  }

  const i8 match = static_cast<i8>(match_score);
  const i8 mismatch = static_cast<i8>(mismatch_score);
  const auto scoring =
      gap_open_score.has_value()
          ? ScoreScheme::make(match,
                              mismatch,
                              static_cast<i8>(*gap_open_score),
                              static_cast<i8>(*gap_extend_score))
          : ScoreScheme::simple_linear(match, mismatch, static_cast<i8>(gap_score));
  if (!scoring) {
    std::print(stderr, "error: invalid scoring scheme\n");
    return 1;
  }

  const Batches batches = batch(*queries, *targets, {.max_batch_size = max_batch_size});
  Arena arena;
  const AlignResult result = align(*queries,
                                   *targets,
                                   batches,
                                   *scoring,
                                   {
                                       .mode = AlignmentMode::Local,
                                       .kernel = parse_kernel(kernel_name),
                                       .score_threshold = score_threshold,
                                   },
                                   arena);
  const auto output =
      write_output({.path = output_path, .format = parse_output_format(output_format_name)},
                   *queries,
                   *targets,
                   target_fasta,
                   result);
  if (!output) {
    std::print(stderr, "error: {}\n", output.error());
    return 1;
  }
}
