#pragma once

#include "base.h"
#include <vector>

namespace actoralign {
  
enum class CigarKind : u8 {
  Match, Mismatch, Insertion, Deletion
};

struct CigarOp { u32 length; CigarKind kind; };

struct CigarSequence {
  std::vector<CigarOp> ops;

  void push(CigarOp op) {
    if (ops.empty()) {
      ops.push_back(op);
      return;
    }
  
    if (ops.back().kind == op.kind) {
      ops.back().length += op.length;
    } else {
      ops.push_back(op);   
    }
  };
};
}

