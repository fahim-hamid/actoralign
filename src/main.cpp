#include "batch.h"
#include "score.h"
#include "store.h"

#include <CLI/CLI.hpp>

#include <cstdio>
#include <string>

using namespace actoralign;

int main(int argc, char **argv) {
  CLI::App app{"Pairwise sequence alignment"};
  std::string target_fasta;
  std::string query_fasta;
  usize max_batch_size = 16;

  app.add_option("--target", target_fasta, "Target FASTA file")
      ->required()
      ->check(CLI::ExistingFile);
  app.add_option("--query", query_fasta, "Query FASTA file")
      ->required()
      ->check(CLI::ExistingFile);
  app.add_option("--max-batch-size", max_batch_size, "Maximum pairs per batch")
      ->check(CLI::PositiveNumber)
      ->capture_default_str();
  CLI11_PARSE(app, argc, argv);

  auto query = SequenceStore::from_fasta(query_fasta);
  auto target = SequenceStore::from_fasta(target_fasta);
  if (!query || !target) {
    const std::string &error = !query ? query.error() : target.error();
    std::fprintf(stderr, "error: %s\n", error.c_str());
    return 1;
  }

  auto scoring = ScoreScheme::simple_linear(2, -1, -2);
  if (!scoring) {
    std::fprintf(stderr, "error: invalid scoring scheme\n");
    return 1;
  }

  Batches batches = batch(*query, *target, {.max_batch_size = max_batch_size});

  // for (auto batch : batches) {
  //     align(....)
  //     span<>
  // }
}
