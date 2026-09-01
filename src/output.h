#pragma once

#include <expected>
#include <string>
#include <string_view>

#include "align.h"

namespace actoralign {

enum class OutputFormat : u8 {
  Automatic,
  Sam,
  Bam,
  Cram,
  Blast6,
  Blast7,
};

struct OutputConfig {
  std::string path;
  OutputFormat format = OutputFormat::Automatic;
};

[[nodiscard]] std::expected<void, std::string> write_output(const OutputConfig &config,
                                                            const SequenceStore &queries,
                                                            const SequenceStore &targets,
                                                            std::string_view target_fasta_path,
                                                            const AlignResult &result);

} // namespace actoralign
