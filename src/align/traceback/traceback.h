#pragma once

#include "align/align.h"

namespace actoralign {

enum class TracebackStatus : u8 {
  Ok,
  EndpointNotFound,
  InvalidPath,
};

[[nodiscard]] TracebackStatus traceback(SequenceView query,
                                        SequenceView target,
                                        AlignmentScore endpoint,
                                        const ScoreScheme &scoring,
                                        AlignmentMode mode,
                                        Arena &arena,
                                        Alignment &alignment,
                                        CigarSequence &cigar);

} // namespace actoralign
