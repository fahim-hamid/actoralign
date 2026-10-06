#pragma once

#include <string>
#include <vector>

#include "align.h"

namespace actoralign {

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

struct OutContext {
  const SeqStore &queries;
  const SeqStore &targets;
  Scoring scoring;
  std::string target_path;
  std::vector<std::string> query_names;
  std::vector<std::string> target_names;
};

struct Out;

Format out_format(std::string_view path, Format requested);
OutContext out_context(const SeqStore &queries,
                       const SeqStore &targets,
                       Scoring scoring,
                       std::string target_path,
                       Format format);
std::string out_encode(Format format,
                       const OutContext &context,
                       SeqId query,
                       const AlignResult &result);
Out *out_open(std::string_view path, Format format, const OutContext &context);
void out_write(Out *out, std::string_view text);
void out_close(Out *out);

} // namespace actoralign
