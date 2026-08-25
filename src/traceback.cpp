#include "traceback.h"

namespace actoralign {
  
void traceback(Sequence query, Sequence target, const Alignment &scores, Arena &arena, CigarSequence &cigar) {
  Sequence q = query.subspan(scores.query_begin, scores.query_end - scores.query_begin);
  Sequence t = target.subspan(scores.target_begin, scores.target_end - scores.target_begin);

  // Do fast DP on q and t

  // Scalar cigar generation
}

}
