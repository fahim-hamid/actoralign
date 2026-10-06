#include <algorithm>
#include <limits>
#include <type_traits>

#include "align/internal.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/kernels/interseq.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

// Incoming gaps are prepared by the previous cell/row. Local i16 uses
// H - 32768: signed saturation supplies its zero floor, with 65535 score range.
// Global/semiglobal use unbiased scores; only local i32 needs an explicit reset.
template <typename Score, bool Local, bool Linear, bool Padding>
HWY_NOINLINE void interseq_dp(SequenceView query,
                              std::span<const SequenceView> targets,
                              const ScoreScheme &scoring,
                              AlignmentMode mode,
                              Arena &arena,
                              std::span<AlignmentScore> output) {
  const bool target_edge = !Local && (mode == AlignmentMode::SemiGlobalTargetFixed ||
                                      mode == AlignmentMode::SemiGlobalOverlap);
  using D = hn::ScalableTag<Score>;
  using U = hwy::MakeUnsigned<Score>;
  const D d;
  const hn::RebindToUnsigned<D> du;
  const usize lanes = hn::Lanes(d);
  const auto params = kernels::make_params<Score>(scoring, Local ? AlignmentMode::Local : mode);
  const auto origin = hn::Set(d, params.origin);
  const auto match = hn::Set(d, params.match);
  const auto mismatch = hn::Set(d, params.mismatch);
  const auto open = hn::Set(d, params.open);
  const auto extend = hn::Set(d, params.extend);
  const auto add = [](auto a, auto b) HWY_ATTR {
    if constexpr (std::is_same_v<Score, i16>)
      return hn::SaturatedAdd(a, b);
    else
      return hn::Add(a, b);
  };

  const ArenaFrame frame(arena);
  usize extent = 0;
  for (const auto target : targets)
    extent = std::max(extent, target.size());
  AA_CHECK(extent < usize(PTRDIFF_MAX) / sizeof(Score) / (Linear ? 2 : 3) / lanes,
           "intersequence batch exceeds addressable storage");
  const usize values = checked_mul(extent, lanes);
  auto packed = arena.allocate_span<Score>(values);
  auto h = arena.allocate_span<Score>(values + lanes);
  auto f = arena.allocate_span<Score>(Linear ? 0 : values);
  std::fill(packed.begin(), packed.end(), Padding ? Score{-1} : Score{0});
  for (usize lane = 0; lane < targets.size(); ++lane)
    for (usize column = 0; column < targets[lane].size(); ++column)
      packed[column * lanes + lane] = targets[lane][column].value;
  for (usize column = 0; column <= extent; ++column) {
    const auto boundary = hn::Set(d, params.target_boundary(column));
    hn::StoreU(boundary, d, h.data() + column * lanes);
    if constexpr (!Linear)
      if (column != 0)
        hn::StoreU(add(boundary, open), d, f.data() + (column - 1) * lanes);
  }

  // Wide coordinates are committed outside the cell loop. Offsets are unsigned
  // lane-width values; segments contain at most 65536 cells in either width.
  HWY_ALIGN Score scores[D{}.MaxLanes()];
  HWY_ALIGN U offsets[D{}.MaxLanes()];
  Score committed[D{}.MaxLanes()];
  u32 best_rows[D{}.MaxLanes()]{};
  u32 best_bases[D{}.MaxLanes()]{};
  kernels::Endpoint<Score> edges[D{}.MaxLanes()];
  if constexpr (Local)
    std::fill_n(committed, targets.size(), params.origin);
  if (target_edge)
    for (usize lane = 0; lane < targets.size(); ++lane)
      edges[lane] = {
          params.target_boundary(targets[lane].size()), 0, static_cast<u32>(targets[lane].size())};
  auto best = origin;
  auto low = hn::Zero(du);
  const auto one = hn::Set(du, U{1});
  for (usize row = 0; row < query.size(); ++row) {
    const auto q = hn::Set(d, Score(query[row].value));
    auto diagonal = hn::LoadU(d, h.data());
    const auto boundary = hn::Set(d, params.query_boundary(row + 1));
    hn::StoreU(boundary, d, h.data());
    auto horizontal = add(boundary, open);
    for (usize base = 0; base < extent;) {
      const usize end = Local ? base + std::min<usize>(65536, extent - base) : extent;
      auto position = hn::Zero(du);
      for (usize column = base; column < end; ++column) {
        const usize at = column * lanes;
        const auto t = hn::LoadU(d, packed.data() + at);
        const auto compatible = hn::Ne(hn::And(q, t), hn::Zero(d));
        const auto substitution = hn::IfThenElse(compatible, match, mismatch);
        const auto north = hn::LoadU(d, h.data() + at + lanes);
        auto up = [&] {
          if constexpr (Linear)
            return add(north, open);
          else
            return hn::LoadU(d, f.data() + at);
        }();
        auto current = hn::Max(add(diagonal, substitution), up);
        if constexpr (Local && std::is_same_v<Score, i32>)
          current = hn::Max(current, origin);
#if HWY_ARCH_X86 && HWY_TARGET != HWY_SCALAR && HWY_TARGET != HWY_EMU128 &&                        \
    (HWY_COMPILER_GCC || HWY_COMPILER_CLANG)
        // Keep the horizontal input last: reassociating these maxima adds an
        // operation to the carried i32 linear dependency. This emits no instruction.
        if constexpr (Linear && std::is_same_v<Score, i32>)
          asm("" : "+x"(current.raw));
#endif
        current = hn::Max(current, horizontal);
        const auto opened = add(current, open);
        if constexpr (Linear)
          horizontal = opened;
        else {
          horizontal = hn::Max(opened, add(horizontal, extend));
          hn::StoreU(hn::Max(opened, add(up, extend)), d, f.data() + at);
        }
        diagonal = north;
        hn::StoreU(current, d, h.data() + at + lanes);
        if constexpr (Local) {
          // Zero IUPAC padding cannot improve a local best with nonpositive
          // mismatch/gaps. Positive mismatch needs only endpoint masking:
          // padded cells can never feed back into a real target column.
          if constexpr (Padding)
            current = hn::IfThenElse(hn::Gt(t, hn::Set(d, Score{-1})), current, origin);
          const auto improved = hn::Gt(current, best);
          best = hn::Max(best, current);
          low = hn::IfThenElse(hn::RebindMask(du, improved), position, low);
          position = hn::Add(position, one);
        }
      }
      if constexpr (Local) {
        hn::StoreU(best, d, scores);
        for (usize lane = 0; lane < targets.size(); ++lane)
          if (scores[lane] > committed[lane]) {
            committed[lane] = scores[lane];
            best_rows[lane] = static_cast<u32>(row + 1);
            best_bases[lane] = static_cast<u32>(base);
          }
      }
      base = end;
    }
    if (target_edge)
      for (usize lane = 0; lane < targets.size(); ++lane) {
        const kernels::Endpoint<Score> candidate{h[targets[lane].size() * lanes + lane],
                                                 static_cast<u32>(row + 1),
                                                 static_cast<u32>(targets[lane].size())};
        if (kernels::better(candidate, edges[lane]))
          edges[lane] = candidate;
      }
  }

  if constexpr (Local) {
    hn::StoreU(best, d, scores);
    hn::StoreU(low, du, offsets);
    for (usize lane = 0; lane < targets.size(); ++lane) {
      const bool positive = scores[lane] > params.origin;
      output[lane] = {positive ? best_rows[lane] : 0,
                      positive ? u32(best_bases[lane] + offsets[lane] + 1) : 0,
                      params.decode(scores[lane])};
    }
  } else {
    for (usize lane = 0; lane < targets.size(); ++lane) {
      if (targets[lane].empty()) {
        output[lane] = {};
        continue;
      }
      const auto length = static_cast<u32>(targets[lane].size());
      const auto query_length = static_cast<u32>(query.size());
      const kernels::Endpoint<Score> corner{h[length * lanes + lane], query_length, length};
      kernels::Endpoint<Score> query_edge{h[lane], query_length, 0};
      if (mode == AlignmentMode::SemiGlobalQueryFixed || mode == AlignmentMode::SemiGlobalOverlap)
        for (usize column = 1; column <= length; ++column) {
          const kernels::Endpoint<Score> candidate{
              h[column * lanes + lane], query_length, static_cast<u32>(column)};
          if (kernels::better(candidate, query_edge))
            query_edge = candidate;
        }
      kernels::Endpoint<Score> edge{};
      if (target_edge)
        edge = edges[lane];
      output[lane] = kernels::finish(params, {}, query_edge, edge, corner);
    }
  }
}

template <typename Score>
void interseq_kernel(SequenceView query,
                     std::span<const SequenceView> targets,
                     const ScoreScheme &scoring,
                     std::span<AlignmentScore> output,
                     AlignmentMode mode,
                     Arena &arena) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  // Clipping local gap states assumes that extending a gap cannot reward it.
  if (scoring.gap_open > 0 || scoring.gap_extend > 0) {
    std::fill_n(output.begin(), targets.size(), AlignmentScore{});
    return;
  }
  const usize lanes = hn::Lanes(hn::ScalableTag<Score>{});
  for (usize first = 0; first < targets.size(); first += lanes) {
    const usize count = std::min(lanes, targets.size() - first);
    const auto batch = targets.subspan(first, count);
    auto results = output.subspan(first, count);
    if constexpr (std::is_same_v<Score, i16>) {
      usize extent = 0;
      for (const auto target : batch)
        extent = std::max(extent, target.size());
      if (!score_fits_i16(query.size(), extent, scoring, mode)) {
        interseq_kernel<i32>(query, batch, scoring, results, mode, arena);
        continue;
      }
    }
    const auto run = [&]<bool Local, bool Linear>() {
      if constexpr (Local) {
        if (scoring.mismatch > 0)
          interseq_dp<Score, Local, Linear, true>(query, batch, scoring, mode, arena, results);
        else
          interseq_dp<Score, Local, Linear, false>(query, batch, scoring, mode, arena, results);
      } else
        interseq_dp<Score, Local, Linear, false>(query, batch, scoring, mode, arena, results);
    };
    const bool linear = scoring.gap_open == scoring.gap_extend;
    if (mode == AlignmentMode::Local) {
      linear ? run.template operator()<true, true>() : run.template operator()<true, false>();
    } else {
      linear ? run.template operator()<false, true>() : run.template operator()<false, false>();
    }
  }
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
template <typename Score>
void interseq_width(SequenceView query,
                    std::span<const SequenceView> targets,
                    const ScoreScheme &scoring,
                    AlignmentMode mode,
                    Arena &arena,
                    std::span<AlignmentScore> output) {
  AA_ASSERT(output.size() >= targets.size(), "output span is too small");
  if (query.empty() || targets.empty()) {
    std::fill_n(output.begin(), targets.size(), AlignmentScore{});
    return;
  }
  static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
  HWY_EXPORT_T(InterseqDispatch, interseq_kernel<Score>);
  HWY_DYNAMIC_DISPATCH_T(InterseqDispatch)(query, targets, scoring, output, mode, arena);
}

void interseq_i16(SequenceView query,
                  std::span<const SequenceView> targets,
                  const ScoreScheme &scoring,
                  AlignmentMode mode,
                  Arena &arena,
                  std::span<AlignmentScore> output) {
  interseq_width<i16>(query, targets, scoring, mode, arena, output);
}

void interseq_i32(SequenceView query,
                  std::span<const SequenceView> targets,
                  const ScoreScheme &scoring,
                  AlignmentMode mode,
                  Arena &arena,
                  std::span<AlignmentScore> output) {
  interseq_width<i32>(query, targets, scoring, mode, arena, output);
}
} // namespace actoralign
#endif
