#pragma once

#include "align.h"
#include "arena.h"
#include "base.h"
#include "cigar.h"

#include <vector>

namespace actoralign {

void traceback(Sequence query, Sequence target, const Alignment& scores, Arena& arena, CigarSequence& cigar);

};

