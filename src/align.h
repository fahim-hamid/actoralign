#pragma once

#include <atomic>
#include <limits>
#include <vector>

#include "seq.h"

namespace actoralign {

enum class Mode : u8 {
  Local,
  Global,
  Overlap,
  QueryFixed,
  TargetFixed
};
enum class Kernel : u8 {
  Automatic,
  Striped,
  Scan,
  Antidiagonal,
  Interseq
};
enum class CigarKind : u8 {
  Match,
  Mismatch,
  Insertion,
  Deletion
};

struct CigarOp {
  u32 length : 30;
  CigarKind kind : 2;
};

using Cigar = std::vector<CigarOp>;

inline void cigar_push(Cigar &cigar, CigarOp op) {
  if (!cigar.empty() && cigar.back().kind == op.kind)
    cigar.back().length += op.length;
  else
    cigar.push_back(op);
}

struct AlignConfig {
  Mode mode = Mode::Local;
  Kernel kernel = Kernel::Automatic;
  i32 score_threshold = 1;
  usize max_batch = 0;
};

// Optimal end cell of one query/target pair. A zero coordinate means no alignment.
struct AlignScore {
  u32 query_end;
  u32 target_end;
  i32 score;
};

struct Alignment {
  u32 query_begin;
  u32 query_end;
  u32 target_begin;
  u32 target_end;
  i32 score;
  usize cigar_offset;
  usize cigar_count;
};

struct Hit {
  SeqId target;
  Alignment alignment;
};

struct AlignResult {
  std::vector<Hit> hits;
  Cigar cigar;
};

struct Batch {
  SeqId query;
  Kernel kernel;
  usize begin;
  usize end;
};

struct BatchPlan {
  std::vector<SeqId> order;
  std::vector<Batch> batches;
  std::vector<usize> query_offsets{0};
};

enum TraceDir : u8 {
  TRACE_DIAGONAL = 1,
  TRACE_INSERTION = 2,
  TRACE_DELETION = 3,
  TRACE_INSERTION_EXTENDS = 1U << 2,
  TRACE_DELETION_EXTENDS = 1U << 3,
};

struct TraceTable {
  const u8 *cells;
  usize pitch;
  usize cursor;
  u32 query_span;
  u32 target_span;
};

BatchPlan batch_plan_make(const SeqStore &queries,
                          const SeqStore &targets,
                          Scoring scoring,
                          AlignConfig config);
AlignResult batch_merge(std::span<AlignResult> results);
usize batch_width(bool narrow);
bool score_fits_i16(usize query_len, usize target_len, Scoring scoring, Mode mode);
// The kernels of an automatic batch: `wide` scores it at its width, `bytes` runs the local byte
// pass, whose chains hold twice the targets. A batch is resolved when it is scored, so the
// targets redone at the next width are planned as the smaller batch they are.
struct BatchKernels {
  Kernel wide;
  Kernel bytes;
};
BatchKernels kernel_select(usize query_len,
                           usize target_count,
                           usize target_extent,
                           usize target_bases,
                           Scoring scoring,
                           Mode mode);

// What a query has learned about scoring its local batches in bytes (see score_batch).
constexpr u8 BYTES_UNTRIED = 0;
constexpr u8 BYTES_KEPT = 1;
constexpr u8 BYTES_DROPPED = 2;
struct ByteHint {
  std::atomic<u8> state{BYTES_UNTRIED};
};

void score_batch(Kernel kernel,
                 Seq query,
                 Seqs targets,
                 Scoring scoring,
                 Mode mode,
                 Arena *arena,
                 std::span<AlignScore> output,
                 ByteHint *hint = nullptr);
void score_batch_as(Kernel kernel,
                    bool narrow,
                    Seq query,
                    Seqs targets,
                    Scoring scoring,
                    Mode mode,
                    Arena *arena,
                    std::span<AlignScore> output);
// The local byte pass alone, for measurement: a target whose score passed a byte keeps
// SCORE_SATURATED instead of being redone at 16 bits.
constexpr i32 SCORE_SATURATED = std::numeric_limits<i32>::max();
void score_batch_bytes(Kernel kernel,
                       Seq query,
                       Seqs targets,
                       Scoring scoring,
                       Arena *arena,
                       std::span<AlignScore> output);
Alignment traceback(Seq query,
                    Seq target,
                    AlignScore endpoint,
                    Scoring scoring,
                    Mode mode,
                    Arena *arena,
                    Cigar &cigar);

} // namespace actoralign
