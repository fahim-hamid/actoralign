#pragma once

#include <vector>

#include "base.h"

namespace actoralign {

enum class CigarKind : u8 {
  Match,
  Mismatch,
  Insertion,
  Deletion,
};

struct CigarOp {
  u32 length;
  CigarKind kind;
};

struct CigarSequence {
  std::vector<CigarOp> ops;
};

inline void push_cigar_op(CigarSequence &cigar, CigarOp op) {
  if (!cigar.ops.empty() && cigar.ops.back().kind == op.kind) {
    cigar.ops.back().length += op.length;
    return;
  }

  cigar.ops.push_back(op);
}

} // namespace actoralign
