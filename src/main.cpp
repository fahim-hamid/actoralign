#include <CLI/CLI.hpp>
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

  auto scoring = ScoreScheme::simple_linear(2, -1, -2);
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
