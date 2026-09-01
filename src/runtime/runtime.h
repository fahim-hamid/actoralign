#pragma once

#include <expected>
#include <string>

#include "align/align.h"
#include "output/output.h"

namespace actoralign::runtime {

struct Config {
  usize threads = 1;
  usize max_batch_size = 16;
};

[[nodiscard]] std::expected<void, std::string> align_to(const SequenceStore &queries,
                                                        const SequenceStore &targets,
                                                        const ScoreScheme &scoring,
                                                        AlignConfig align_config,
                                                        Config runtime_config,
                                                        output::Writer writer);

} // namespace actoralign::runtime
