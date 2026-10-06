#pragma once

#include <expected>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

#include "align/align.h"

namespace actoralign::output {

enum class Format : u8 {
  Automatic,
  Sam,
  Bam,
  Cram,
  Paf,
  Psl,
  BlastPairwise,
  BlastTabular,
  BlastXml,
  BlastJson,
  ExonerateCigar,
  ExonerateVulgar,
  EmbossPair,
};

struct Config {
  std::string path;
  Format format = Format::Automatic;
  usize line_width = 60;
};

struct Context {
  const SequenceStore &queries;
  const SequenceStore &targets;
  ScoreScheme scoring;
  AlignmentMode mode;
  std::string target_fasta_path;
};

struct Writer {
  Writer(Writer &&) noexcept;
  Writer &operator=(Writer &&) noexcept;
  ~Writer();

  Writer(const Writer &) = delete;
  Writer &operator=(const Writer &) = delete;

private:
  struct State;
  explicit Writer(std::unique_ptr<State> state) noexcept;
  std::unique_ptr<State> state_;

  friend std::expected<Writer, std::string> open(Config, Context);
  friend bool can_encode(const Writer &) noexcept;
  friend std::string encode(const Writer &, SequenceId, const AlignmentResult &);
  friend std::expected<void, std::string> write(Writer &, SequenceId, const AlignmentResult &);
  friend std::expected<void, std::string> write(Writer &, SequenceId, std::string_view);
  friend std::expected<void, std::string> finish(Writer &);
};

[[nodiscard]] std::expected<Format, std::string> resolve_format(const Config &config);
[[nodiscard]] std::expected<Writer, std::string> open(Config config, Context context);
[[nodiscard]] bool can_encode(const Writer &writer) noexcept;
[[nodiscard]] std::string encode(const Writer &writer,
                                 SequenceId query,
                                 const AlignmentResult &result);
[[nodiscard]] std::expected<void, std::string> write(Writer &writer,
                                                     SequenceId query,
                                                     const AlignmentResult &result);
[[nodiscard]] std::expected<void, std::string> write(Writer &writer,
                                                     SequenceId query,
                                                     std::string_view encoded);
[[nodiscard]] std::expected<void, std::string> finish(Writer &writer);

} // namespace actoralign::output
