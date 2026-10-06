#pragma once

#include "base.h"

namespace actoralign::instrument {

enum class Metric : u8 {
  Run,
  Input,
  Parse,
  BatchBuild,
  Batch,
  ActorCompute,
  Kernel,
  Traceback,
  TracebackDp,
  Cigar,
  ActorCoordinator,
  ActorOutput,
  Output,
  Count,
};

enum class Counter : u8 {
  Queries,
  Targets,
  Pairs,
  Batches,
  Workers,
  Alignments,
  CigarOps,
  TracebackAttempts,
  TracebackFailures,
  Count,
};

void init() noexcept;
void count(Counter counter, u64 value = 1) noexcept;

class Scope {
public:
  explicit Scope(Metric metric, u64 work = 0) noexcept;
  ~Scope();

  Scope(const Scope &) = delete;
  Scope &operator=(const Scope &) = delete;

private:
  Metric metric_;
  u64 work_;
  u64 started_ = 0;
  u64 children_ = 0;
  Scope *parent_ = nullptr;
};

} // namespace actoralign::instrument

#define AA_INSTRUMENT_JOIN_(lhs, rhs) lhs##rhs
#define AA_INSTRUMENT_JOIN(lhs, rhs) AA_INSTRUMENT_JOIN_(lhs, rhs)
#define AA_TIME(metric)                                                                            \
  ::actoralign::instrument::Scope AA_INSTRUMENT_JOIN(_aa_scope_, __COUNTER__)(                     \
      ::actoralign::instrument::Metric::metric)
#define AA_TIME_WORK(metric, work)                                                                 \
  ::actoralign::instrument::Scope AA_INSTRUMENT_JOIN(_aa_scope_, __COUNTER__)(                     \
      ::actoralign::instrument::Metric::metric, static_cast<::actoralign::u64>(work))
#define AA_COUNT(counter, value)                                                                   \
  ::actoralign::instrument::count(::actoralign::instrument::Counter::counter,                      \
                                  static_cast<::actoralign::u64>(value))
