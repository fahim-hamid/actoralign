#pragma once

#include "out.h"

namespace actoralign {

// Scores every query against every target on `threads` CAF workers and writes
// each query's hits, in input order, through `out`.
void run_align(const SeqStore &queries,
               const SeqStore &targets,
               Scoring scoring,
               AlignConfig config,
               usize threads,
               Format format,
               const OutContext &context,
               Out *out);

} // namespace actoralign
