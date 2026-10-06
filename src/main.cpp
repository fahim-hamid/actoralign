#include <CLI/CLI.hpp>
#include <limits>
#include <map>
#include <optional>
#include <string>

#include "run.h"

using namespace actoralign;

struct Options {
  std::string target;
  std::string query;
  std::string output;
  Mode mode = Mode::Local;
  Kernel kernel = Kernel::Automatic;
  Format format = Format::Automatic;
  usize max_batch = 0;
  usize threads = os_processor_count();
  std::optional<i32> score_threshold;
  i32 match = 2;
  i32 mismatch = -1;
  i32 gap = -2;
  std::optional<i32> gap_open;
  std::optional<i32> gap_extend;
};

int main(int argc, char **argv) {
  CLI::App app{"Pairwise sequence alignment"};
  Options o;
  const std::map<std::string, Mode> modes{{"local", Mode::Local},
                                          {"global", Mode::Global},
                                          {"overlap", Mode::Overlap},
                                          {"query-fixed", Mode::QueryFixed},
                                          {"target-fixed", Mode::TargetFixed}};
  const std::map<std::string, Kernel> kernels{{"automatic", Kernel::Automatic},
                                              {"striped", Kernel::Striped},
                                              {"scan", Kernel::Scan},
                                              {"antidiagonal", Kernel::Antidiagonal},
                                              {"interseq", Kernel::Interseq}};
  const std::map<std::string, Format> formats{{"auto", Format::Automatic},
                                              {"sam", Format::Sam},
                                              {"bam", Format::Bam},
                                              {"cram", Format::Cram},
                                              {"paf", Format::Paf},
                                              {"psl", Format::Psl},
                                              {"blast-pairwise", Format::BlastPairwise},
                                              {"blast-tabular", Format::BlastTabular},
                                              {"blast-xml", Format::BlastXml},
                                              {"blast-json", Format::BlastJson},
                                              {"exonerate-cigar", Format::ExonerateCigar},
                                              {"exonerate-vulgar", Format::ExonerateVulgar},
                                              {"emboss-pair", Format::EmbossPair}};
  const auto positive = CLI::Range(1, static_cast<i32>(std::numeric_limits<i8>::max()));
  const auto negative = CLI::Range(static_cast<i32>(std::numeric_limits<i8>::min()), -1);

  app.add_option("--target", o.target, "Target FASTA file")->required()->check(CLI::ExistingFile);
  app.add_option("--query", o.query, "Query FASTA file")->required()->check(CLI::ExistingFile);
  app.add_option("-o,--output", o.output, "Output file, or - for standard output")->required();
  app.add_option("--mode",
                 o.mode,
                 "local, global, overlap (free end gaps on both), query-fixed (whole query "
                 "aligned) or target-fixed (whole target aligned)")
      ->transform(CLI::CheckedTransformer(modes))
      ->default_str("local");
  app.add_option("--kernel", o.kernel, "Alignment scoring kernel")
      ->transform(CLI::CheckedTransformer(kernels))
      ->default_str("automatic");
  app.add_option("--output-format", o.format, "Output format")
      ->transform(CLI::CheckedTransformer(formats))
      ->default_str("auto");
  app.add_option(
         "--max-batch-size", o.max_batch, "Maximum pairs per batch; 0 selects automatically")
      ->capture_default_str();
  app.add_option("--threads", o.threads, "Compute worker threads")
      ->check(CLI::PositiveNumber)
      ->capture_default_str();
  app.add_option("--score-threshold",
                 o.score_threshold,
                 "Minimum score to report (inclusive); default 1 for local and none otherwise");
  app.add_option("--match", o.match, "Match score")->check(positive)->capture_default_str();
  app.add_option("--mismatch", o.mismatch, "Mismatch score")
      ->check(negative)
      ->capture_default_str();
  auto *gap =
      app.add_option("--gap", o.gap, "Linear gap score")->check(negative)->capture_default_str();
  auto *gap_open =
      app.add_option("--gap-open", o.gap_open, "Score for opening a gap")->check(negative);
  auto *gap_extend =
      app.add_option("--gap-extend", o.gap_extend, "Score for extending a gap")->check(negative);
  gap->excludes(gap_open)->excludes(gap_extend);
  gap_open->needs(gap_extend);
  gap_extend->needs(gap_open);
  CLI11_PARSE(app, argc, argv);

  const Scoring scoring{static_cast<i8>(o.match),
                        static_cast<i8>(o.mismatch),
                        static_cast<i8>(o.gap_open.value_or(o.gap)),
                        static_cast<i8>(o.gap_extend.value_or(o.gap))};
  if (const char *reason = scoring_validate(scoring))
    fatal("{}", reason);
  const Format format = out_format(o.output, o.format);
  const SeqStore queries = fasta_load(o.query);
  const SeqStore targets = fasta_load(o.target);
  const OutContext context = out_context(queries, targets, scoring, o.target, format);
  Out *out = out_open(o.output, format, context);

  const AlignConfig config{
      .mode = o.mode,
      .kernel = o.kernel,
      .score_threshold =
          o.score_threshold.value_or(o.mode == Mode::Local ? 1 : std::numeric_limits<i32>::min()),
      .max_batch = o.max_batch,
  };
  run_align(queries, targets, scoring, config, o.threads, format, context, out);
  out_close(out);
}
