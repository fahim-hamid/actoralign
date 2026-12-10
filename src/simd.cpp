#include <algorithm>
#include <array>
#include <limits>
#include <optional>
#include <type_traits>
#include <vector>

#include "align.h"

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "simd.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "hwy/per_target.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

// ---------------------------------------------------------------------------
// Score model
//
// Local mode runs on signed scores and every other mode on unsigned ones; the sign is the
// floor. A gap penalty is always an unsigned saturating subtraction, so a gap term never drops
// below 0. In local mode 0 is the Smith-Waterman restart: a diagonal term that goes negative
// loses the signed maximum against the floored gap terms, so no cell needs flooring of its
// own. In the other modes cells are stored as `true - minimum`, where `minimum` is a lower
// bound on every cell and on every gap opened from one, so no term ever goes negative, the
// unsigned maximum is exact, and the full width of the type carries scores. A substitution is
// a plain add. Only local mode can pass the type's range, because the planner admits a
// non-local batch to a width only when its whole span fits; a local lane whose maximum passes
// `ceiling` is redone in the wider width.
//
// Every kernel below is the same recurrence over a different geometry. In Gotoh's letters, H
// is the cell, E the gap that consumes target bases (it runs along a row) and F the gap that
// consumes query bases (it runs down a column):
//
//   H(i,j) = max(H(i-1,j-1) + s(i,j), E(i,j), F(i,j))
//   E(i,j) = max(H(i,j-1) + open, E(i,j-1) + extend)
//   F(i,j) = max(H(i-1,j) + open, F(i-1,j) + extend)
//
// `dp_cell` and `gap_next` are those three lines; a kernel owns only how it fetches the
// neighbours and where it stores the results.

constexpr i32 SATURATED = std::numeric_limits<i32>::max();
constexpr usize BEST_BLOCK = 32;
constexpr usize STRIPE_BLOCK_BYTES = 4096;
constexpr usize STRIP_BYTES = 24 * 1024;

// Local mode is the only mode that looks at every cell: for its endpoint and for the ceiling.
template <typename Score>
constexpr bool TRACKED = std::is_signed_v<Score>;

// The two penalties as unsigned magnitudes. Every body copies the uniforms it reads, this
// struct first, out of its state struct into locals: a copy that only inlined helpers see
// stays in registers, where a member of the escaped state would be reloaded after every store.
template <typename Score>
struct Gaps {
  using VU = hn::Vec<hn::RebindToUnsigned<hn::ScalableTag<Score>>>;
  VU open;
  VU extend;
};

// The constants of one launch.
template <typename Score>
struct Dp {
  using D = hn::ScalableTag<Score>;
  using V = hn::Vec<D>;
  using DU = hn::RebindToUnsigned<D>;
  using VU = hn::Vec<DU>;

  Mode mode;
  Scoring scoring;
  Score bias;
  Score ceiling;
  Gaps<Score> gaps;
};

i8 dp_substitution(Scoring scoring, u8 query_base, u8 target_base) {
  return (query_base & target_base) != 0 ? scoring.match : scoring.mismatch;
}

template <typename Score>
Dp<Score> dp_make(Scoring scoring, Mode mode, usize query_length, usize target_extent) {
  using U = hwy::MakeUnsigned<Score>;
  const i64 shorter = static_cast<i64>(std::min(query_length, target_extent));
  const i64 longer = static_cast<i64>(std::max(query_length, target_extent));
  const i64 minimum = static_cast<i64>(scoring.mismatch) * shorter + 2 * scoring.gap_open +
                      static_cast<i64>(scoring.gap_extend) * longer;
  return Dp<Score>{
      .mode = mode,
      .scoring = scoring,
      .bias = static_cast<Score>(mode == Mode::Local ? 0 : -minimum),
      .ceiling = static_cast<Score>(std::numeric_limits<Score>::max() - scoring.match),
      .gaps = {hn::Set(typename Dp<Score>::DU{}, static_cast<U>(-scoring.gap_open)),
               hn::Set(typename Dp<Score>::DU{}, static_cast<U>(-scoring.gap_extend))},
  };
}

bool mode_offers_bottom(Mode mode) {
  return mode == Mode::QueryFixed || mode == Mode::Overlap;
}

bool mode_offers_right(Mode mode) {
  return mode == Mode::TargetFixed || mode == Mode::Overlap;
}

// Boundaries of the DP matrix, biased: position 0 is the corner, position k the cell after k
// bases of the query (row) or the target (column) against nothing.
template <typename Score>
Score dp_boundary(const Dp<Score> &dp, usize position, bool penalized) {
  if (!penalized || position == 0)
    return dp.bias;
  return static_cast<Score>(static_cast<i64>(dp.bias) + dp.scoring.gap_open +
                            static_cast<i64>(position - 1) * dp.scoring.gap_extend);
}

template <typename Score>
Score dp_query_boundary(const Dp<Score> &dp, usize position) {
  return dp_boundary(dp, position, dp.mode == Mode::Global || dp.mode == Mode::QueryFixed);
}

template <typename Score>
Score dp_target_boundary(const Dp<Score> &dp, usize position) {
  return dp_boundary(dp, position, dp.mode == Mode::Global || dp.mode == Mode::TargetFixed);
}

// ---------------------------------------------------------------------------
// The recurrence.

template <typename Score>
HWY_INLINE typename Dp<Score>::V gap_open(const Gaps<Score> &gaps, typename Dp<Score>::V h) {
  using D = typename Dp<Score>::D;
  using DU = typename Dp<Score>::DU;
  return hn::BitCast(D{}, hn::SaturatedSub(hn::BitCast(DU{}, h), gaps.open));
}

template <typename Score>
HWY_INLINE typename Dp<Score>::V gap_extend(const Gaps<Score> &gaps, typename Dp<Score>::V gap) {
  using D = typename Dp<Score>::D;
  using DU = typename Dp<Score>::DU;
  return hn::BitCast(D{}, hn::SaturatedSub(hn::BitCast(DU{}, gap), gaps.extend));
}

// A gap of arbitrary length, for the prefix pass of the scan kernel.
template <typename Score>
HWY_INLINE typename Dp<Score>::V gap_by(typename Dp<Score>::V h, Score magnitude) {
  using D = typename Dp<Score>::D;
  using DU = typename Dp<Score>::DU;
  const auto penalty = hn::Set(DU{}, static_cast<hwy::MakeUnsigned<Score>>(magnitude));
  return hn::BitCast(D{}, hn::SaturatedSub(hn::BitCast(DU{}, h), penalty));
}

// The gap entering the next cell: opened from this cell, or in affine scoring the better of
// that and the gap passing through.
template <bool Linear, typename Score>
HWY_INLINE typename Dp<Score>::V gap_next(const Gaps<Score> &gaps,
                                          typename Dp<Score>::V h,
                                          typename Dp<Score>::V passing) {
  if constexpr (Linear)
    return gap_open(gaps, h);
  else
    return hn::Max(gap_open(gaps, h), gap_extend(gaps, passing));
}

template <typename V>
HWY_INLINE V dp_cell(V diagonal, V substitution, V e, V f) {
  return hn::Max(hn::Max(hn::Add(diagonal, substitution), e), f);
}

// The running maximum of a tracked kernel; nothing elsewhere.
template <typename Score>
HWY_INLINE typename Dp<Score>::V track(typename Dp<Score>::V best, typename Dp<Score>::V h) {
  if constexpr (TRACKED<Score>)
    return hn::Max(best, h);
  else
    return best;
}

// The scalar form, for the boundary cells a kernel seeds by hand.
template <typename T>
T gap_open(Scoring scoring, T h) {
  return static_cast<T>(std::max<i64>(0, static_cast<i64>(h) + scoring.gap_open));
}

// ---------------------------------------------------------------------------
// Buffers
//
// A tile is a buffer of vectors addressed by (index, chain): `index` runs along the kernel's
// geometry (a segment, a column, a row), `chain` selects one of the instances a kernel runs in
// lockstep, one Score vector wide. Kernels read and write tiles only through `tile_at`.

template <typename T>
struct Tile {
  T *data;
  usize pitch;
};

template <typename T>
Tile<T> tile_make(Arena *arena, usize indices, usize pitch) {
  return {arena_push<T>(arena, indices * pitch), pitch};
}

template <typename Score, typename T>
HWY_INLINE T *tile_at(Tile<T> tile, usize index, usize chain = 0) {
  return tile.data + index * tile.pitch + chain * hn::Lanes(hn::ScalableTag<Score>{});
}

// ---------------------------------------------------------------------------
// Endpoints
//
// Every mode reports the best cell of an allowed set under one tie rule: higher score, then
// smaller query end, then smaller target end. Local allows every cell, global the corner,
// query-fixed the last query row, target-fixed the last target column, overlap both edges.

template <typename Score>
struct Best {
  Score score;
  u32 query_end;
  u32 target_end;
};

template <typename Score>
bool best_offer(Best<Score> *best, Score score, u32 query_end, u32 target_end) {
  const bool better =
      score > best->score ||
      (score == best->score && (query_end < best->query_end ||
                                (query_end == best->query_end && target_end < best->target_end)));
  if (better)
    *best = {score, query_end, target_end};
  return better;
}

template <typename Score>
Best<Score> best_init(const Dp<Score> &dp, usize query_length, usize target_length) {
  constexpr u32 NONE = std::numeric_limits<u32>::max();
  Best<Score> best{std::numeric_limits<Score>::lowest(), NONE, NONE};
  const auto rows = static_cast<u32>(query_length);
  const auto columns = static_cast<u32>(target_length);
  if (dp.mode == Mode::Local)
    best = {0, 0, 0};
  if (mode_offers_bottom(dp.mode))
    best_offer(&best, dp_query_boundary(dp, query_length), rows, 0);
  if (mode_offers_right(dp.mode))
    best_offer(&best, dp_target_boundary(dp, target_length), 0, columns);
  return best;
}

template <typename Score>
AlignScore best_result(const Dp<Score> &dp, Best<Score> best, bool saturated) {
  if (saturated)
    return {best.query_end, best.target_end, SATURATED};
  return {best.query_end,
          best.target_end,
          static_cast<i32>(static_cast<i64>(best.score) - static_cast<i64>(dp.bias))};
}

usize longest(Seqs targets) {
  usize result = 0;
  for (const Seq target : targets)
    result = std::max(result, target.size());
  return result;
}

// ---------------------------------------------------------------------------
// The striped layout (striped and scan kernels)
//
// Lanes hold query positions `lane * segments + segment` of a block of query rows; one step is
// one target position (a column) over every segment, so the stripe is the work-group and a
// segment the work-item. Blocks of STRIPE_BLOCK_BYTES keep the stripes in L1 for long queries;
// a block's bottom row reaches the next block through `boundary` (H) and `boundary_gap` (F),
// one entry per column, and column 0 of the next block is the query boundary at the block's
// bottom.

// Built once per call: the query profile, one stripe of substitution scores per target base
// and block so a column's substitution is a load folded into its add; column 0 of every
// block; and row 0 of the first block with the gap opened from it.
template <typename Score>
struct Stripes {
  usize block_rows;
  usize values;
  usize pitch;
  usize blocks;
  i64 step;
  const Score *profile;
  const Score *initial;
  const Score *target_boundary;
  const Score *target_boundary_gap;
};

template <typename Score>
Stripes<Score> stripes_make(const Dp<Score> &dp, Seq query, usize extent, Arena *arena) {
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  const usize block_rows = STRIPE_BLOCK_BYTES / sizeof(Score);
  const usize values = ((std::min(query.size(), block_rows) + lanes - 1) / lanes) * lanes;
  const usize blocks = (query.size() + block_rows - 1) / block_rows;
  // Stripes are allocated one cache line apart from a multiple of the stripe size, so the
  // stripes and profile rows a column touches do not share L1 sets.
  const usize pitch = values + 64 / sizeof(Score);
  Score *profile = arena_push<Score>(arena, 16 * blocks * pitch);
  Score *initial = arena_push<Score>(arena, blocks * pitch);
  std::fill_n(profile, 16 * blocks * pitch, Score{0});
  std::fill_n(initial, blocks * pitch, Score{0});
  for (usize block = 0; block < blocks; ++block) {
    const usize begin = block * block_rows;
    const usize rows = std::min(block_rows, query.size() - begin);
    const usize segments = (rows + lanes - 1) / lanes;
    for (usize segment = 0; segment < segments; ++segment)
      for (usize lane = 0; lane < lanes; ++lane) {
        const usize local = lane * segments + segment;
        if (local >= rows)
          continue;
        const usize offset = segment * lanes + lane;
        initial[block * pitch + offset] = dp_query_boundary(dp, begin + local + 1);
        for (usize base = 0; base < 16; ++base)
          profile[(base * blocks + block) * pitch + offset] =
              static_cast<Score>(dp_substitution(dp.scoring, query[begin + local].value, base));
      }
  }
  Score *top = arena_push<Score>(arena, extent + 1);
  Score *top_gap = arena_push<Score>(arena, extent + 1);
  for (usize position = 0; position <= extent; ++position) {
    top[position] = dp_target_boundary(dp, position);
    top_gap[position] = gap_open(dp.scoring, top[position]);
  }
  return Stripes<Score>{
      .block_rows = block_rows,
      .values = values,
      .pitch = pitch,
      .blocks = blocks,
      // The penalty per row a gap pays while it crosses a whole lane.
      .step = -std::max(dp.scoring.gap_open, dp.scoring.gap_extend),
      .profile = profile,
      .initial = initial,
      .target_boundary = top,
      .target_boundary_gap = top_gap,
  };
}

// One block of query rows; `bottom` is the element holding the block's last row.
struct StripeBlock {
  usize index;
  usize query_begin;
  usize query_rows;
  usize segments;
  usize bottom_segment;
  usize bottom_lane;
  usize bottom;
};

template <typename Score>
StripeBlock stripe_block(const Stripes<Score> &stripes, Seq query, usize index) {
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  const usize query_begin = index * stripes.block_rows;
  const usize query_rows = std::min(stripes.block_rows, query.size() - query_begin);
  const usize segments = (query_rows + lanes - 1) / lanes;
  const usize bottom_segment = (query_rows - 1) % segments;
  const usize bottom_lane = (query_rows - 1) / segments;
  return StripeBlock{
      .index = index,
      .query_begin = query_begin,
      .query_rows = query_rows,
      .segments = segments,
      .bottom_segment = bottom_segment,
      .bottom_lane = bottom_lane,
      .bottom = bottom_segment * lanes + bottom_lane,
  };
}

// The profile stripe of one target base in one block.
template <typename Score>
HWY_INLINE const Score *stripe_profile(const Stripes<Score> &stripes, usize block, u8 base) {
  return stripes.profile + (base * stripes.blocks + block) * stripes.pitch;
}

// Right-edge candidates: every row of the block against the whole target.
template <typename Score>
void stripe_offer_right(const StripeBlock &block, const Score *h, u32 columns, Best<Score> *best) {
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  for (usize offset = 0; offset < block.segments * lanes; ++offset) {
    const usize local = offset % lanes * block.segments + offset / lanes + 1;
    if (local <= block.query_rows)
      best_offer(best, h[offset], static_cast<u32>(block.query_begin + local), columns);
  }
}

// Local candidates in the striped layout (striped, scan): when the column maximum can improve
// the best or tie it with a smaller end, find its first query position in the stripe. The
// first cell of the winning lane holding the maximum is where its running maximum last rose,
// which `low` records per lane in blocks of BEST_BLOCK segments, unless a later correction
// pass raised it: those passes touch a prefix of `touched` segments, searched first. Nothing
// else needs searching: a tie whose first cell lies past the best's query end finds nothing
// in either place and offers nothing.
template <typename Score>
HWY_INLINE void stripe_offer(const Dp<Score> &dp,
                             typename Dp<Score>::V column_best,
                             typename Dp<Score>::V low,
                             usize touched,
                             const Score *stripe,
                             usize segments,
                             usize query_offset,
                             u32 column,
                             Best<Score> *best,
                             bool *saturated) {
  const typename Dp<Score>::D d;
  if (hn::AllTrue(d, hn::Lt(column_best, hn::Set(d, best->score))))
    return;
  const usize lanes = hn::Lanes(d);
  const Score maximum = hn::ReduceMax(d, column_best);
  if (maximum > dp.ceiling)
    *saturated = true;
  const auto wanted = hn::Set(d, maximum);
  const usize lane = hn::FindKnownFirstTrue(d, hn::Eq(column_best, wanted));
  const usize first = query_offset + lane * segments + 1;
  usize limit = segments;
  if (maximum == best->score) {
    if (first >= best->query_end)
      return;
    limit = std::min(segments, best->query_end - first);
  }
  const auto search = [&](usize begin, usize end) {
    for (usize segment = begin; segment < std::min(end, limit); ++segment) {
      const auto equal = hn::Eq(hn::LoadU(d, stripe + segment * lanes), wanted);
      if (static_cast<usize>(hn::FindFirstTrue(d, equal)) == lane) {
        best_offer(best, maximum, static_cast<u32>(first + segment), column);
        return true;
      }
    }
    return false;
  };
  const usize block =
      segments > BEST_BLOCK ? static_cast<usize>(hn::ExtractLane(low, lane)) * BEST_BLOCK : 0;
  if (block <= touched)
    search(0, std::max(touched, block + BEST_BLOCK));
  else if (!search(0, touched))
    search(block, block + BEST_BLOCK);
}

// The striped layout holds query positions `lane * segments + segment`. Given, per lane, the F
// leaving its last row computed from its own rows, a prefix maximum over the lanes yields the
// F leaving each lane with every lane above it accounted for: a gap crossing a whole lane
// pays `step` per row. Striped and scan both settle the column gap with it.
template <typename Score>
HWY_INLINE typename Dp<Score>::V stripe_prefix(typename Dp<Score>::V leaving,
                                               usize segments,
                                               i64 step) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const usize lanes = hn::Lanes(d);
  const i64 highest = std::numeric_limits<Score>::max();
  for (usize distance = 1; distance < lanes; distance *= 2) {
    const auto penalty =
        static_cast<Score>(std::min(step * static_cast<i64>(segments * distance), highest));
    V shifted = gap_by<Score>(hn::SlideUpLanes(d, leaving, distance), penalty);
    shifted = hn::IfThenElse(hn::FirstN(d, distance), hn::Zero(d), shifted);
    leaving = hn::Max(leaving, shifted);
  }
  return leaving;
}

// ---------------------------------------------------------------------------
// Striped kernel (Farrar)
//
// F is carried in a register down the segments and settled afterwards by lazy-F passes. Two
// targets run as chains so their recurrences overlap.

template <typename Score, bool Linear>
struct Striped {
  Dp<Score> dp;
  Seq query;
  Stripes<Score> stripes;
  Score *h_prev[2];
  Score *h_next[2];
  Score *e_state[2];
  Score *boundary[2];
  Score *boundary_gap[2];
  Seq target[2];
  Best<Score> best[2];
  bool saturated[2];
  Score top_left[2];
  StripeBlock block;
};

template <typename Score, bool Linear>
Striped<Score, Linear> striped_setup(
    Seq query, Seqs targets, Scoring scoring, Mode mode, Arena *arena) {
  const usize extent = longest(targets);
  const Dp<Score> dp = dp_make<Score>(scoring, mode, query.size(), extent);
  const Stripes<Score> stripes = stripes_make(dp, query, extent, arena);
  const usize pitch = stripes.pitch;
  Score *buffers = arena_push<Score>(arena, 6 * pitch);
  Score *edges = arena_push<Score>(arena, 4 * (extent + 1));
  return Striped<Score, Linear>{
      .dp = dp,
      .query = query,
      .stripes = stripes,
      .h_prev = {buffers, buffers + pitch},
      .h_next = {buffers + 2 * pitch, buffers + 3 * pitch},
      .e_state = {buffers + 4 * pitch, buffers + 5 * pitch},
      .boundary = {edges, edges + (extent + 1)},
      .boundary_gap = {edges + 2 * (extent + 1), edges + 3 * (extent + 1)},
  };
}

template <typename Score, bool Linear>
void striped_begin(Striped<Score, Linear> &s, usize chain, Seq target) {
  s.target[chain] = target;
  s.best[chain] = best_init(s.dp, s.query.size(), target.size());
  s.saturated[chain] = false;
}

template <typename Score, bool Linear>
void striped_block_begin(Striped<Score, Linear> &s, usize index, usize chains) {
  s.block = stripe_block(s.stripes, s.query, index);
  for (usize chain = 0; chain < chains; ++chain) {
    std::copy_n(s.stripes.initial + index * s.stripes.pitch, s.stripes.values, s.h_next[chain]);
    if constexpr (!Linear)
      std::fill_n(s.e_state[chain], s.stripes.values, Score{0});
    // The first block starts from the target boundary; later blocks from the carried row.
    s.top_left[chain] = index == 0 ? s.stripes.target_boundary[0] : s.boundary[chain][0];
  }
}

// Lazy F (Farrar): push the in-column gap down the stripe while it still improves a cell
// (linear) or while extending it still beats opening one from the corrected cell (affine). The
// first segment where it cannot ends the correction; the strict affine test applied to linear
// gaps is why parasail's striped functions and SSW return wrong linear scores.
template <typename Score>
struct LazyF {
  typename Dp<Score>::V column_best;
  usize touched;
};

template <bool Linear, typename Score>
HWY_INLINE LazyF<Score> striped_lazy_f(const Gaps<Score> &gaps,
                                       Score *h,
                                       usize segments,
                                       typename Dp<Score>::V f,
                                       Score top_gap,
                                       typename Dp<Score>::V column_best) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const usize lanes = hn::Lanes(d);
  usize touched = 0;
  for (usize pass = 1; pass < lanes; ++pass) {
    f = hn::InsertLane(hn::Slide1Up(d, f), 0, top_gap);
    usize segment = 0;
    for (; segment < segments; ++segment) {
      Score *const address = h + segment * lanes;
      const V stored = hn::LoadU(d, address);
      const V corrected = hn::Max(stored, f);
      hn::StoreU(corrected, d, address);
      column_best = track<Score>(column_best, corrected);
      const V extended = gap_extend(gaps, f);
      const bool done = Linear ? hn::AllTrue(d, hn::Eq(corrected, stored))
                               : hn::AllFalse(d, hn::Gt(extended, gap_open(gaps, corrected)));
      if (done)
        break;
      f = extended;
    }
    touched = std::max(touched, std::min(segment + 1, segments));
    if (segment < segments)
      break;
  }
  return {column_best, touched};
}

// One column of the block for `Chains` targets starting at `first`: the recurrence down the
// segments, the lazy-F correction, the carry to the next block, then the column's candidates.
template <usize Chains, typename Score, bool Linear>
HWY_INLINE void striped_column(Striped<Score, Linear> &s, usize first, usize column) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  // Uniforms (see Gaps); lanes is a constant of the target.
  const Gaps<Score> gaps = s.dp.gaps;
  const usize lanes = hn::Lanes(d);
  const usize segments = s.block.segments;
  const bool first_block = s.block.index == 0;
  const bool last_block = s.block.index + 1 == s.stripes.blocks;
  const Score *row[Chains];
  Score *h_prev[Chains];
  Score *h_next[Chains];
  Score *e_state[Chains];
  Score top_gap[Chains];
  Score top[Chains];
  V h_diag[Chains];
  V f[Chains];
  V column_best[Chains];
  V snapshot[Chains];
  V low[Chains];
  for (usize chain = 0; chain < Chains; ++chain) {
    const usize which = first + chain;
    std::swap(s.h_prev[which], s.h_next[which]);
    h_prev[chain] = s.h_prev[which];
    h_next[chain] = s.h_next[which];
    e_state[chain] = s.e_state[which];
    row[chain] = stripe_profile(s.stripes, s.block.index, s.target[which][column - 1].value);
    top_gap[chain] =
        first_block ? s.stripes.target_boundary_gap[column] : s.boundary_gap[which][column];
    top[chain] = first_block ? s.stripes.target_boundary[column] : s.boundary[which][column];
    const V last = hn::LoadU(d, h_prev[chain] + (segments - 1) * lanes);
    h_diag[chain] = hn::InsertLane(hn::Slide1Up(d, last), 0, s.top_left[which]);
    f[chain] = hn::InsertLane(hn::Zero(d), 0, top_gap[chain]);
    column_best[chain] = hn::Zero(d);
    snapshot[chain] = hn::Zero(d);
    low[chain] = hn::Zero(d);
  }

  const usize block_step = TRACKED<Score> ? BEST_BLOCK : segments;
  for (usize block = 0; block < segments; block += block_step) {
    const usize block_end = std::min(segments, block + block_step);
    HWY_UNROLL(4)
    for (usize segment = block; segment < block_end; ++segment) {
      const usize offset = segment * lanes;
      for (usize chain = 0; chain < Chains; ++chain) {
        const V h_left = hn::LoadU(d, h_prev[chain] + offset);
        const V substitution = hn::LoadU(d, row[chain] + offset);
        V e;
        if constexpr (Linear) {
          e = gap_open(gaps, h_left);
        } else {
          e = gap_next<Linear>(gaps, h_left, hn::LoadU(d, e_state[chain] + offset));
          hn::StoreU(e, d, e_state[chain] + offset);
        }
        const V h = dp_cell(h_diag[chain], substitution, e, f[chain]);
        hn::StoreU(h, d, h_next[chain] + offset);
        column_best[chain] = track<Score>(column_best[chain], h);
        f[chain] = gap_next<Linear>(gaps, h, f[chain]);
        h_diag[chain] = h_left;
      }
    }
    // One compare per block remembers which block last raised each lane's maximum (see
    // stripe_offer); a stripe of one block has nothing to remember.
    if (TRACKED<Score> && segments > BEST_BLOCK)
      for (usize chain = 0; chain < Chains; ++chain) {
        const auto improved = hn::Gt(column_best[chain], snapshot[chain]);
        low[chain] = hn::IfThenElse(
            improved, hn::Set(d, static_cast<Score>(block / BEST_BLOCK)), low[chain]);
        snapshot[chain] = column_best[chain];
      }
  }

  for (usize chain = 0; chain < Chains; ++chain) {
    const usize which = first + chain;
    const LazyF<Score> lazy = striped_lazy_f<Linear>(
        gaps, h_next[chain], segments, f[chain], top_gap[chain], column_best[chain]);
    column_best[chain] = lazy.column_best;
    s.top_left[which] = top[chain];
    if (!last_block) {
      // The F leaving the block's bottom row, with every lane above accounted for: the last
      // lane of the prefix over the F each lane computed from its own rows.
      const V leaving = stripe_prefix<Score>(f[chain], segments, s.stripes.step);
      s.boundary_gap[which][column] = hn::ExtractLane(leaving, lanes - 1);
      s.boundary[which][column] = h_next[chain][s.block.bottom];
    }
    if constexpr (TRACKED<Score>)
      stripe_offer(s.dp,
                   column_best[chain],
                   low[chain],
                   lazy.touched,
                   h_next[chain],
                   segments,
                   s.block.query_begin,
                   static_cast<u32>(column),
                   &s.best[which],
                   &s.saturated[which]);
    if (last_block && mode_offers_bottom(s.dp.mode))
      best_offer(&s.best[which],
                 h_next[chain][s.block.bottom],
                 static_cast<u32>(s.query.size()),
                 static_cast<u32>(column));
  }
}

template <typename Score, bool Linear>
void striped_block_end(Striped<Score, Linear> &s, usize chain) {
  // Column 0 of the next block starts from this block's bottom row against nothing.
  s.boundary[chain][0] = dp_query_boundary(s.dp, s.block.query_begin + s.block.query_rows);
  if (mode_offers_right(s.dp.mode))
    stripe_offer_right(
        s.block, s.h_next[chain], static_cast<u32>(s.target[chain].size()), &s.best[chain]);
}

template <typename Score, bool Linear>
AlignScore striped_finish(const Striped<Score, Linear> &s, usize chain) {
  Best<Score> best = s.best[chain];
  if (s.dp.mode == Mode::Global)
    best_offer(&best,
               s.h_next[chain][s.block.bottom],
               static_cast<u32>(s.query.size()),
               static_cast<u32>(s.target[chain].size()));
  return best_result(s.dp, best, s.saturated[chain]);
}

template <typename Score, bool Linear>
HWY_NOINLINE void kernel_striped(Seq query,
                                 Seqs targets,
                                 Scoring scoring,
                                 Mode mode,
                                 Arena *arena,
                                 std::span<AlignScore> output) {
  const ArenaTemp frame(arena);
  Striped<Score, Linear> s = striped_setup<Score, Linear>(query, targets, scoring, mode, arena);
  // Two targets run as chains for linear gaps; an affine pair measured no faster on long
  // stripes and slower on short ones.
  constexpr usize CHAINS = Linear ? 2 : 1;
  for (usize first = 0; first < targets.size(); first += CHAINS) {
    const usize count = std::min(CHAINS, targets.size() - first);
    for (usize chain = 0; chain < count; ++chain)
      striped_begin(s, chain, targets[first + chain]);
    const usize shorter =
        count == 2 ? std::min(s.target[0].size(), s.target[1].size()) : s.target[0].size();
    for (usize block = 0; block < s.stripes.blocks; ++block) {
      striped_block_begin(s, block, count);
      // Both chains while both have columns left, then each on its own; a target that passed
      // the ceiling is redone at the next width, so its remaining columns are not computed.
      usize column = 1;
      if (count == 2)
        for (; column <= shorter && !s.saturated[0] && !s.saturated[1]; ++column)
          striped_column<2>(s, 0, column);
      for (usize chain = 0; chain < count; ++chain)
        for (usize rest = column; rest <= s.target[chain].size() && !s.saturated[chain]; ++rest)
          striped_column<1>(s, chain, rest);
      for (usize chain = 0; chain < count; ++chain)
        striped_block_end(s, chain);
    }
    for (usize chain = 0; chain < count; ++chain)
      output[first + chain] = striped_finish(s, chain);
  }
}

// ---------------------------------------------------------------------------
// Scan kernel (Daily)
//
// The striped layout, but F is settled by a prefix maximum over the lanes instead of lazy-F
// passes.

template <typename Score, bool Linear>
struct Scan {
  Dp<Score> dp;
  Seq query;
  Stripes<Score> stripes;
  Score *h_prev;
  Score *h_next;
  Score *h_pass;
  Score *e_state;
  Score *boundary;
  Score *boundary_gap;
  Seq target;
  Best<Score> best;
  bool saturated;
  StripeBlock block;
  Score top_left;
};

template <typename Score, bool Linear>
Scan<Score, Linear> scan_setup(Seq query, Seqs targets, Scoring scoring, Mode mode, Arena *arena) {
  const usize extent = longest(targets);
  const Dp<Score> dp = dp_make<Score>(scoring, mode, query.size(), extent);
  const Stripes<Score> stripes = stripes_make(dp, query, extent, arena);
  const usize pitch = stripes.pitch;
  Score *buffers = arena_push<Score>(arena, 4 * pitch);
  Score *edges = arena_push<Score>(arena, 2 * (extent + 1));
  return Scan<Score, Linear>{
      .dp = dp,
      .query = query,
      .stripes = stripes,
      .h_prev = buffers,
      .h_next = buffers + pitch,
      .h_pass = buffers + 2 * pitch,
      .e_state = buffers + 3 * pitch,
      .boundary = edges,
      .boundary_gap = edges + (extent + 1),
  };
}

template <typename Score, bool Linear>
void scan_target_begin(Scan<Score, Linear> &s, Seq target) {
  s.target = target;
  s.best = best_init(s.dp, s.query.size(), target.size());
  s.saturated = false;
}

template <typename Score, bool Linear>
void scan_block_begin(Scan<Score, Linear> &s, usize index) {
  s.block = stripe_block(s.stripes, s.query, index);
  std::copy_n(s.stripes.initial + index * s.stripes.pitch, s.stripes.values, s.h_prev);
  if constexpr (!Linear)
    std::fill_n(s.e_state, s.stripes.values, Score{0});
  s.top_left = index == 0 ? s.stripes.target_boundary[0] : s.boundary[0];
}

// The F and the column maximum a settling pass carries from segment to segment.
template <typename Score>
struct ScanCarry {
  typename Dp<Score>::V f;
  typename Dp<Score>::V column_best;
};

// Settles segments `begin .. end` with the F carried in.
template <bool Linear, typename Score>
HWY_INLINE ScanCarry<Score> scan_apply(const Gaps<Score> &gaps,
                                       const Score *h_pass,
                                       Score *h_next,
                                       usize begin,
                                       usize end,
                                       ScanCarry<Score> carry) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const usize lanes = hn::Lanes(d);
  for (usize segment = begin; segment < end; ++segment) {
    const usize offset = segment * lanes;
    const V h = hn::Max(hn::LoadU(d, h_pass + offset), carry.f);
    hn::StoreU(h, d, h_next + offset);
    carry.column_best = track<Score>(carry.column_best, h);
    carry.f = gap_next<Linear>(gaps, h, carry.f);
  }
  return carry;
}

// One column of the block: the recurrence with the F each lane can see on its own, the prefix
// over the lanes, then the settled cells and the column's candidates.
template <typename Score, bool Linear>
HWY_INLINE void scan_column(Scan<Score, Linear> &s, usize column) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  // Uniforms (see Gaps); lanes is a constant of the target.
  const Gaps<Score> gaps = s.dp.gaps;
  const usize lanes = hn::Lanes(d);
  const usize segments = s.block.segments;
  const bool first_block = s.block.index == 0;
  const Score *const h_prev = s.h_prev;
  Score *const h_next = s.h_next;
  Score *const h_pass = s.h_pass;
  Score *const e_state = s.e_state;
  const Score top = first_block ? s.stripes.target_boundary[column] : s.boundary[column];
  const Score top_gap =
      first_block ? s.stripes.target_boundary_gap[column] : s.boundary_gap[column];
  const Score *row = stripe_profile(s.stripes, s.block.index, s.target[column - 1].value);
  const V last = hn::LoadU(d, h_prev + (segments - 1) * lanes);
  V h_diag = hn::InsertLane(hn::Slide1Up(d, last), 0, s.top_left);
  V f = hn::InsertLane(hn::Zero(d), 0, top_gap);

  for (usize segment = 0; segment < segments; ++segment) {
    const usize offset = segment * lanes;
    const V h_left = hn::LoadU(d, h_prev + offset);
    const V substitution = hn::LoadU(d, row + offset);
    V e;
    if constexpr (Linear) {
      e = gap_open(gaps, h_left);
    } else {
      e = gap_next<Linear>(gaps, h_left, hn::LoadU(d, e_state + offset));
      hn::StoreU(e, d, e_state + offset);
    }
    const V h = dp_cell(h_diag, substitution, e, f);
    hn::StoreU(h, d, h_pass + offset);
    f = gap_next<Linear>(gaps, h, f);
    h_diag = h_left;
  }

  // The F entering each lane is the F leaving the lane above it.
  ScanCarry<Score> carry{
      hn::InsertLane(
          hn::Slide1Up(d, stripe_prefix<Score>(f, segments, s.stripes.step)), 0, Score{0}),
      hn::Zero(d)};
  carry = scan_apply<Linear>(gaps, h_pass, h_next, 0, s.block.bottom_segment + 1, carry);
  s.boundary_gap[column] = hn::ExtractLane(carry.f, s.block.bottom_lane);
  carry = scan_apply<Linear>(gaps, h_pass, h_next, s.block.bottom_segment + 1, segments, carry);
  const V column_best = carry.column_best;
  std::swap(s.h_prev, s.h_next);
  s.boundary[column] = s.h_prev[s.block.bottom];
  s.top_left = top;

  if constexpr (TRACKED<Score>)
    stripe_offer(s.dp,
                 column_best,
                 hn::Zero(d),
                 segments,
                 s.h_prev,
                 segments,
                 s.block.query_begin,
                 static_cast<u32>(column),
                 &s.best,
                 &s.saturated);
  if (s.block.index + 1 == s.stripes.blocks && mode_offers_bottom(s.dp.mode))
    best_offer(&s.best,
               s.h_prev[s.block.bottom],
               static_cast<u32>(s.query.size()),
               static_cast<u32>(column));
}

template <typename Score, bool Linear>
void scan_block_end(Scan<Score, Linear> &s) {
  s.boundary[0] = dp_query_boundary(s.dp, s.block.query_begin + s.block.query_rows);
  if (mode_offers_right(s.dp.mode))
    stripe_offer_right(s.block, s.h_prev, static_cast<u32>(s.target.size()), &s.best);
}

template <typename Score, bool Linear>
AlignScore scan_finish(Scan<Score, Linear> &s) {
  if (s.dp.mode == Mode::Global)
    best_offer(&s.best,
               s.boundary[s.target.size()],
               static_cast<u32>(s.query.size()),
               static_cast<u32>(s.target.size()));
  return best_result(s.dp, s.best, s.saturated);
}

template <typename Score, bool Linear>
HWY_NOINLINE void kernel_scan(Seq query,
                              Seqs targets,
                              Scoring scoring,
                              Mode mode,
                              Arena *arena,
                              std::span<AlignScore> output) {
  const ArenaTemp frame(arena);
  Scan<Score, Linear> s = scan_setup<Score, Linear>(query, targets, scoring, mode, arena);
  for (usize index = 0; index < targets.size(); ++index) {
    scan_target_begin(s, targets[index]);
    for (usize block = 0; block < s.stripes.blocks; ++block) {
      scan_block_begin(s, block);
      for (usize column = 1; column <= s.target.size(); ++column)
        scan_column(s, column);
      scan_block_end(s);
    }
    output[index] = scan_finish(s);
  }
}

// ---------------------------------------------------------------------------
// Antidiagonal kernel
//
// Lanes hold consecutive query positions of one antidiagonal, so a block's three neighbours are
// the previous two antidiagonals at the same and the preceding position. Blocks run from the
// last to the first because `h_next` aliases `h_prev2` and the block below reads the cell this
// block overwrites. Buffers carry one block of padding in front so the loads one lane back never
// address below them; `slot` maps a query position to its element.

// Lanes hold different bases, so the substitution is a lookup. A key is a base with BIAS_SLOT
// in the high byte: one byte shuffle in a 16-entry table yields (score + 128, 128) and the
// widening multiply-add by (1, -1) produces the signed score on the multiplier pipe. The table
// is indexed by the AND of the two keys: entry k is a match exactly when k != 0, and entry
// BIAS_SLOT holds 128.

constexpr u8 BIAS_SLOT = 15;

HWY_INLINE u16 antidiagonal_key(Base base) {
  return static_cast<u16>(base.value | (BIAS_SLOT << 8));
}

// Keys are 16-bit whatever the score width; the table is a 128-bit block repeated across the
// full vector width.
template <typename Score>
using KeyTag = hn::Rebind<u16, hn::ScalableTag<Score>>;
template <typename Score>
using TableTag = hn::Repartition<u8, hn::ScalableTag<Score>>;

template <typename Score>
hn::Vec<TableTag<Score>> antidiagonal_table(Scoring scoring) {
  alignas(16) u8 table[16];
  for (usize key = 0; key < 16; ++key) {
    const int score = key == BIAS_SLOT ? 0 : dp_substitution(scoring, 15, static_cast<u8>(key));
    table[key] = static_cast<u8>(score + 128);
  }
  return hn::LoadDup128(TableTag<Score>{}, table);
}

template <typename Score>
HWY_INLINE typename Dp<Score>::V antidiagonal_lookup(hn::Vec<TableTag<Score>> table,
                                                     hn::Vec<KeyTag<Score>> keys) {
  using DK = KeyTag<Score>;
  const typename Dp<Score>::D d;
  const hn::Rebind<i16, DK> d16;
  const hn::Repartition<i8, DK> d8;
  const hn::Repartition<u8, DK> du8;
  const auto bytes = hn::TableLookupBytes(table, hn::BitCast(du8, keys));
  // Built per use on purpose: a live register for it costs more than the folded load.
  const auto pattern = hn::BitCast(d8, hn::Set(d16, static_cast<i16>(0xFF01)));
  const auto scores = hn::SatWidenMulPairwiseAdd(d16, bytes, pattern);
  if constexpr (sizeof(Score) == 2)
    return hn::BitCast(d, scores);
  else
    return hn::BitCast(d, hn::PromoteTo(hn::RebindToSigned<decltype(d)>{}, scores));
}

template <typename Score, bool Linear>
struct Antidiagonal {
  Dp<Score> dp;
  Seq query;
  usize elements;
  Score *h_a;
  Score *h_b;
  Score *e_state;
  Score *f_state;
  u16 *query_keys;
  u16 *target_keys;
  hn::Vec<TableTag<Score>> table;
  Seq target;
  Score *h_prev2;
  Score *h_prev1;
  Best<Score> best;
  bool saturated;
};

template <typename Score, bool Linear>
Antidiagonal<Score, Linear> antidiagonal_setup(
    Seq query, Seqs targets, Scoring scoring, Mode mode, Arena *arena) {
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  const usize blocks = (query.size() + 2 + lanes - 1) / lanes + 1;
  const usize elements = (blocks + 1) * lanes;
  const usize extent = longest(targets);
  const auto scores = [&] {
    const usize bytes = align_up(elements * sizeof(Score), 4096) + 1024;
    return static_cast<Score *>(arena_push_bytes(arena, bytes));
  };
  Antidiagonal<Score, Linear> s{
      .dp = dp_make<Score>(scoring, mode, query.size(), extent),
      .query = query,
      .elements = elements,
      .h_a = scores(),
      .h_b = scores(),
      .e_state = Linear ? nullptr : scores(),
      .f_state = Linear ? nullptr : scores(),
      .query_keys = arena_push<u16>(arena, elements + lanes) + lanes + 1,
      .target_keys = arena_push<u16>(arena, extent + 2 * lanes) + lanes,
      .table = antidiagonal_table<Score>(scoring),
  };
  std::fill_n(s.query_keys - lanes - 1, elements + lanes, antidiagonal_key(Base{0}));
  for (usize index = 0; index < query.size(); ++index)
    s.query_keys[index] = antidiagonal_key(query[index]);
  return s;
}

template <typename Score, bool Linear>
void antidiagonal_target_begin(Antidiagonal<Score, Linear> &s, Seq target) {
  s.target = target;
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  // The target is keyed in reverse so a block's query and target keys both load forwards.
  std::fill_n(s.target_keys - lanes, target.size() + 2 * lanes, antidiagonal_key(Base{0}));
  for (usize index = 0; index < target.size(); ++index)
    s.target_keys[index] = antidiagonal_key(target[target.size() - 1 - index]);
  std::fill_n(s.h_a, s.elements, Score{0});
  std::fill_n(s.h_b, s.elements, Score{0});
  if constexpr (!Linear) {
    std::fill_n(s.e_state, s.elements, Score{0});
    std::fill_n(s.f_state, s.elements, Score{0});
  }
  s.h_prev2 = s.h_a;
  s.h_prev1 = s.h_b;
  s.h_prev2[lanes + 0] = s.dp.bias;
  s.h_prev1[lanes + 0] = dp_target_boundary(s.dp, 1);
  s.h_prev1[lanes + 1] = dp_query_boundary(s.dp, 1);
  s.best = best_init(s.dp, s.query.size(), target.size());
  s.saturated = false;
}

// What one antidiagonal's blocks read and write: the uniforms of the step (see Gaps).
template <typename Score>
struct AntidiagonalStep {
  Gaps<Score> gaps;
  hn::Vec<TableTag<Score>> table;
  usize index;
  const u16 *query_keys;
  const u16 *target_keys;
  const Score *h_prev2;
  const Score *h_prev1;
  Score *h_next;
  Score *e_state;
  Score *f_state;
};

// One block of the antidiagonal: the lanes at query positions `position ..`.
template <bool Linear, typename Score>
HWY_INLINE typename Dp<Score>::V antidiagonal_block(const AntidiagonalStep<Score> &a,
                                                    usize position) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const KeyTag<Score> dk;
  const usize slot = position + hn::Lanes(d);
  const auto q = hn::LoadU(dk, a.query_keys + position - 1);
  const auto t = hn::LoadU(dk, a.target_keys + position - a.index);
  const V substitution = antidiagonal_lookup<Score>(a.table, hn::And(q, t));
  const V h_left = hn::Load(d, a.h_prev1 + slot);
  const V h_up = hn::LoadU(d, a.h_prev1 + slot - 1);
  const V h_diag = hn::LoadU(d, a.h_prev2 + slot - 1);
  V e;
  V f;
  if constexpr (Linear) {
    e = gap_open(a.gaps, h_left);
    f = gap_open(a.gaps, h_up);
  } else {
    e = gap_next<Linear>(a.gaps, h_left, hn::Load(d, a.e_state + slot));
    f = gap_next<Linear>(a.gaps, h_up, hn::LoadU(d, a.f_state + slot - 1));
    hn::Store(e, d, a.e_state + slot);
    hn::Store(f, d, a.f_state + slot);
  }
  const V h = dp_cell(h_diag, substitution, e, f);
  hn::Store(h, d, a.h_next + slot);
  return h;
}

// Local candidates: the diagonal's maximum rose or tied, so find its first query position.
template <typename Score, bool Linear>
void antidiagonal_offer(Antidiagonal<Score, Linear> &s,
                        typename Dp<Score>::V diagonal_best,
                        const Score *h_next,
                        usize index,
                        usize query_begin,
                        usize query_end) {
  const typename Dp<Score>::D d;
  if (hn::AllTrue(d, hn::Lt(diagonal_best, hn::Set(d, s.best.score))))
    return;
  const Score maximum = hn::ReduceMax(d, diagonal_best);
  if (maximum > s.dp.ceiling)
    s.saturated = true;
  const auto tie_limit = std::min(static_cast<isize>(query_end), isize{s.best.query_end} - 1);
  const isize limit = maximum > s.best.score    ? static_cast<isize>(query_end)
                      : maximum == s.best.score ? tie_limit
                                                : isize{-1};
  const auto wanted = hn::Set(d, maximum);
  const usize lanes = hn::Lanes(d);
  for (isize position = static_cast<isize>(query_begin); position <= limit; position += lanes) {
    const usize slot = static_cast<usize>(position) + lanes;
    const intptr_t lane = hn::FindFirstTrue(d, hn::Eq(hn::LoadU(d, h_next + slot), wanted));
    if (lane < 0)
      continue;
    const auto found = static_cast<usize>(position + lane);
    if (static_cast<isize>(found) <= limit)
      best_offer(&s.best, maximum, static_cast<u32>(found), static_cast<u32>(index - found));
    break;
  }
}

// One antidiagonal: its blocks from the last to the first, the two boundary cells, then the
// diagonal's candidates.
template <typename Score, bool Linear>
HWY_INLINE void antidiagonal_step(Antidiagonal<Score, Linear> &s, usize index) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  // lanes is a constant of the target; through `s` it would cost a division per diagonal.
  const usize lanes = hn::Lanes(d);
  const usize rows = s.query.size();
  const usize columns = s.target.size();
  const usize query_begin = index > columns ? index - columns : 1;
  const usize query_end = std::min(rows, index - 1);
  const usize first_block = query_begin / lanes;
  const usize last_block = query_end / lanes;
  Score *const h_next = s.h_prev2;
  // The target is keyed in reverse, so a block's target keys start `columns - index` further in.
  const AntidiagonalStep<Score> a{
      .gaps = s.dp.gaps,
      .table = s.table,
      .index = index,
      .query_keys = s.query_keys,
      .target_keys = s.target_keys + columns,
      .h_prev2 = s.h_prev2,
      .h_prev1 = s.h_prev1,
      .h_next = h_next,
      .e_state = s.e_state,
      .f_state = s.f_state,
  };

  // Only the two edge blocks hold lanes outside the diagonal, so only they take the mask.
  const auto masked = [&](usize block, V h) HWY_ATTR {
    const usize position = block * lanes;
    const usize skip = query_begin > position ? query_begin - position : 0;
    const auto valid = hn::AndNot(hn::FirstN(d, skip), hn::FirstN(d, query_end + 1 - position));
    return hn::IfThenElse(valid, h, hn::Zero(d));
  };
  V diagonal_best = antidiagonal_block<Linear>(a, last_block * lanes);
  if constexpr (TRACKED<Score>)
    diagonal_best = masked(last_block, diagonal_best);
  for (usize block = last_block; block-- > first_block + 1;) {
    const V h = antidiagonal_block<Linear>(a, block * lanes);
    diagonal_best = track<Score>(diagonal_best, h);
  }
  if (first_block != last_block) {
    const V h = antidiagonal_block<Linear>(a, first_block * lanes);
    if constexpr (TRACKED<Score>)
      diagonal_best = hn::Max(diagonal_best, masked(first_block, h));
  }
  if (index <= columns) {
    h_next[lanes + 0] = dp_target_boundary(s.dp, index);
    if constexpr (!Linear)
      s.e_state[lanes + 0] = s.f_state[lanes + 0] = Score{0};
  }
  if (index <= rows) {
    h_next[lanes + index] = dp_query_boundary(s.dp, index);
    if constexpr (!Linear)
      s.e_state[lanes + index] = s.f_state[lanes + index] = Score{0};
  }

  if constexpr (TRACKED<Score>)
    antidiagonal_offer(s, diagonal_best, h_next, index, query_begin, query_end);
  if (mode_offers_bottom(s.dp.mode) && index > rows)
    best_offer(
        &s.best, h_next[lanes + rows], static_cast<u32>(rows), static_cast<u32>(index - rows));
  if (mode_offers_right(s.dp.mode) && index > columns) {
    const usize position = index - columns;
    best_offer(
        &s.best, h_next[lanes + position], static_cast<u32>(position), static_cast<u32>(columns));
  }
  s.h_prev2 = s.h_prev1;
  s.h_prev1 = h_next;
}

template <typename Score, bool Linear>
AlignScore antidiagonal_finish(Antidiagonal<Score, Linear> &s) {
  const usize lanes = hn::Lanes(typename Dp<Score>::D{});
  if (s.dp.mode == Mode::Global)
    best_offer(&s.best,
               s.h_prev1[lanes + s.query.size()],
               static_cast<u32>(s.query.size()),
               static_cast<u32>(s.target.size()));
  return best_result(s.dp, s.best, s.saturated);
}

template <typename Score, bool Linear>
HWY_NOINLINE void kernel_antidiagonal(Seq query,
                                      Seqs targets,
                                      Scoring scoring,
                                      Mode mode,
                                      Arena *arena,
                                      std::span<AlignScore> output) {
  const ArenaTemp frame(arena);
  Antidiagonal<Score, Linear> s =
      antidiagonal_setup<Score, Linear>(query, targets, scoring, mode, arena);
  for (usize index = 0; index < targets.size(); ++index) {
    antidiagonal_target_begin(s, targets[index]);
    for (usize diagonal = 2; diagonal <= query.size() + s.target.size(); ++diagonal)
      antidiagonal_step(s, diagonal);
    output[index] = antidiagonal_finish(s);
  }
}

// ---------------------------------------------------------------------------
// Intersequence kernel
//
// Lanes hold targets, so the recurrence has no in-vector dependency; one step is one query row
// across a strip of columns. Strips are sized to keep the per-strip working set in L1, and
// `Chains` vectors of targets run per column so two recurrences are in flight. E is carried in a
// register along the row, F lives in the strip (`f_state`), and the strip's left edge is kept
// per row (`h_edge`, `e_edge`) so the next strip can continue from it. Substitutions come from
// a target profile: one stream of scores per query base over the batch, so a cell's
// substitution is a load folded into its add, as in the striped kernel.

template <typename Score, usize Chains>
constexpr usize INTERSEQ_LANES = Chains * hn::MaxLanes(typename Dp<Score>::D{});

// Local endpoints for the intersequence layout. The running maximum per lane is compared to
// the committed one once per row; a lane that rose is searched for the first cell holding it,
// starting at the block of BEST_BLOCK columns that last raised it.
template <typename Score, usize Chains>
struct Tracker {
  typename Dp<Score>::V running[Chains];
  typename Dp<Score>::V committed_running[Chains];
  typename Dp<Score>::V low[Chains];
  Score committed[INTERSEQ_LANES<Score, Chains>];
  bool saturated[INTERSEQ_LANES<Score, Chains>];
  usize saturated_count;
};

template <typename Score, bool Linear, usize Chains>
struct Interseq {
  Dp<Score> dp;
  Seq query;
  Seqs targets;
  usize rows;
  usize extent;
  usize row_stride;
  usize second_extent;
  usize strip;
  Tile<i8> profile;
  Tile<Score> h_up;
  Tile<Score> h_mid;
  Tile<Score> f_state;
  Tile<Score> h_edge;
  Tile<Score> e_edge;
  Best<Score> best[INTERSEQ_LANES<Score, Chains>];
  Tracker<Score, Chains> tracker;
  usize begin;
  usize width;
  usize edge_lanes[INTERSEQ_LANES<Score, Chains>];
  usize edge_count;
  typename Dp<Score>::V h_diag[Chains];
};

template <typename Score, bool Linear, usize Chains>
Interseq<Score, Linear, Chains> interseq_setup(
    Seq query, Seqs targets, Scoring scoring, Mode mode, Arena *arena) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const usize lanes = hn::Lanes(d);
  const usize total = Chains * lanes;
  const usize rows = query.size();
  const usize extent = longest(targets);
  const usize strip = std::min(extent, STRIP_BYTES / (total * sizeof(Score) * (Linear ? 2 : 3)));
  Interseq<Score, Linear, Chains> s{
      .dp = dp_make<Score>(scoring, mode, rows, extent),
      .query = query,
      .targets = targets,
      .rows = rows,
      .extent = extent,
      // One column more than the extent between rows, so the rows do not share L1 sets.
      .row_stride = extent + 1,
      .second_extent = Chains == 2 && targets.size() > lanes ? longest(targets.subspan(lanes)) : 0,
      .strip = strip,
      .profile = tile_make<i8>(arena, 16 * (extent + 1), total),
      .h_up = tile_make<Score>(arena, strip, total),
      .h_mid = tile_make<Score>(arena, TRACKED<Score> ? strip : 0, total),
      .f_state = tile_make<Score>(arena, Linear ? 0 : strip, total),
      .h_edge = tile_make<Score>(arena, rows + 1, total),
      .e_edge = tile_make<Score>(arena, Linear ? 0 : rows + 1, total),
  };
  const Gaps<Score> gaps = s.dp.gaps;
  // Only the rows for bases the query holds are built; padding lanes and columns score 0.
  bool used[16] = {};
  for (const Base base : query)
    used[base.value] = true;
  for (usize base = 0; base < 16; ++base) {
    if (!used[base])
      continue;
    i8 *row = tile_at<Score>(s.profile, base * s.row_stride);
    std::fill_n(row, extent * total, i8{0});
    for (usize lane = 0; lane < targets.size(); ++lane)
      for (usize column = 0; column < targets[lane].size(); ++column)
        row[column * total + lane] =
            dp_substitution(scoring, static_cast<u8>(base), targets[lane][column].value);
  }
  for (usize row = 0; row <= rows; ++row)
    for (usize chain = 0; chain < Chains; ++chain) {
      const V boundary = hn::Set(d, dp_query_boundary(s.dp, row));
      hn::StoreU(boundary, d, tile_at<Score>(s.h_edge, row, chain));
      if constexpr (!Linear)
        hn::StoreU(gap_open(gaps, boundary), d, tile_at<Score>(s.e_edge, row, chain));
    }
  for (usize lane = 0; lane < targets.size(); ++lane)
    s.best[lane] = best_init(s.dp, rows, targets[lane].size());
  for (usize chain = 0; chain < Chains; ++chain) {
    s.tracker.running[chain] = hn::Zero(d);
    s.tracker.committed_running[chain] = hn::Zero(d);
    s.tracker.low[chain] = hn::Zero(d);
  }
  return s;
}

template <typename Score, bool Linear, usize Chains>
void interseq_strip_begin(Interseq<Score, Linear, Chains> &s, usize begin) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  const Gaps<Score> gaps = s.dp.gaps;
  s.begin = begin;
  s.width = std::min(s.strip, s.extent - begin);
  for (usize column = 0; column < s.width; ++column)
    for (usize chain = 0; chain < Chains; ++chain) {
      const V boundary = hn::Set(d, dp_target_boundary(s.dp, begin + column + 1));
      hn::StoreU(boundary, d, tile_at<Score>(s.h_up, column, chain));
      if constexpr (!Linear)
        hn::StoreU(gap_open(gaps, boundary), d, tile_at<Score>(s.f_state, column, chain));
    }
  s.edge_count = 0;
  for (usize lane = 0; mode_offers_right(s.dp.mode) && lane < s.targets.size(); ++lane) {
    const usize length = s.targets[lane].size();
    if (length > begin && length <= begin + s.width)
      s.edge_lanes[s.edge_count++] = lane;
  }
  // A later strip may hold a tie at a smaller row; letting scores equal to the committed
  // maximum count as improvements once per strip keeps the tie rule.
  for (usize chain = 0; chain < Chains; ++chain) {
    s.tracker.committed_running[chain] =
        hn::Sub(s.tracker.committed_running[chain], hn::Set(d, Score{1}));
    s.tracker.running[chain] = s.tracker.committed_running[chain];
    s.h_diag[chain] = hn::Set(d, dp_target_boundary(s.dp, begin));
  }
}

// Commits the lanes whose running maximum rose in this row, whose cells are in `cells`.
template <usize Active, typename Score, bool Linear, usize Chains>
void interseq_commit(Interseq<Score, Linear, Chains> &s, usize row, Tile<Score> cells) {
  const typename Dp<Score>::D d;
  const usize lanes = hn::Lanes(d);
  Tracker<Score, Chains> &tracker = s.tracker;
  HWY_ALIGN Score scores[INTERSEQ_LANES<Score, Chains>];
  HWY_ALIGN Score offsets[INTERSEQ_LANES<Score, Chains>];
  for (usize chain = 0; chain < Active; ++chain) {
    if (hn::AllFalse(d, hn::Gt(tracker.running[chain], tracker.committed_running[chain])))
      continue;
    hn::Store(tracker.running[chain], d, scores + chain * lanes);
    hn::Store(tracker.low[chain], d, offsets + chain * lanes);
    const usize last = std::min(s.targets.size(), (chain + 1) * lanes);
    for (usize lane = chain * lanes; lane < last; ++lane) {
      if (scores[lane] < tracker.committed[lane])
        continue;
      if (scores[lane] > s.dp.ceiling && !tracker.saturated[lane]) {
        tracker.saturated[lane] = true;
        ++tracker.saturated_count;
      }
      if (scores[lane] == tracker.committed[lane] && row >= s.best[lane].query_end)
        continue;
      usize column = static_cast<usize>(offsets[lane]) * BEST_BLOCK;
      while (tile_at<Score>(cells, column)[lane] != scores[lane])
        ++column;
      tracker.committed[lane] = scores[lane];
      best_offer(&s.best[lane],
                 scores[lane],
                 static_cast<u32>(row),
                 static_cast<u32>(s.begin + column + 1));
    }
    tracker.committed_running[chain] = tracker.running[chain];
  }
}

// One query row across the strip for `Active` chains: the recurrence along the columns, then
// the row's candidates. The second chain stops once its longest target is behind the strip.
template <usize Active, typename Score, bool Linear, usize Chains>
HWY_INLINE void interseq_row(Interseq<Score, Linear, Chains> &s, usize row) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  // Uniforms (see Gaps).
  const Gaps<Score> gaps = s.dp.gaps;
  const usize width = s.width;
  const Tile<Score> h_up_tile = s.h_up;
  const Tile<Score> f_state = s.f_state;
  // Scores are kept as bytes to halve the stream; the widening load runs on the shuffle pipe.
  const Tile<i8> profile{tile_at<Score>(s.profile, s.query[row - 1].value * s.row_stride + s.begin),
                         s.profile.pitch};
  const hn::Rebind<i8, typename Dp<Score>::D> d8;
  const hn::RebindToSigned<typename Dp<Score>::D> ds;
  V h_edge[Active];
  V e[Active];
  V h[Active];
  V h_diag[Active];
  V running[Active];
  V snapshot[Active];
  V low[Active];
  for (usize chain = 0; chain < Active; ++chain) {
    h_edge[chain] = hn::LoadU(d, tile_at<Score>(s.h_edge, row, chain));
    e[chain] =
        Linear ? gap_open(gaps, h_edge[chain]) : hn::LoadU(d, tile_at<Score>(s.e_edge, row, chain));
    h[chain] = h_edge[chain];
    h_diag[chain] = s.h_diag[chain];
    running[chain] = s.tracker.running[chain];
    snapshot[chain] = running[chain];
    low[chain] = s.tracker.low[chain];
  }

  const usize block_step = TRACKED<Score> ? BEST_BLOCK : width;
  for (usize block = 0; block < width; block += block_step) {
    const usize block_end = std::min(width, block + block_step);
    HWY_UNROLL(2)
    for (usize column = block; column < block_end; ++column) {
      for (usize chain = 0; chain < Active; ++chain) {
        V substitution;
        if constexpr (sizeof(Score) == 1)
          substitution = hn::LoadU(d, tile_at<Score>(profile, column, chain));
        else
          substitution = hn::BitCast(
              d, hn::PromoteTo(ds, hn::LoadU(d8, tile_at<Score>(profile, column, chain))));
        const V h_up = hn::LoadU(d, tile_at<Score>(h_up_tile, column, chain));
        const V f =
            Linear ? gap_open(gaps, h_up) : hn::LoadU(d, tile_at<Score>(f_state, column, chain));
        h[chain] = dp_cell(h_diag[chain], substitution, e[chain], f);
        e[chain] = gap_next<Linear>(gaps, h[chain], e[chain]);
        if constexpr (!Linear)
          hn::StoreU(
              gap_next<Linear>(gaps, h[chain], f), d, tile_at<Score>(f_state, column, chain));
        hn::StoreU(h[chain], d, tile_at<Score>(h_up_tile, column, chain));
        running[chain] = track<Score>(running[chain], h[chain]);
        h_diag[chain] = h_up;
      }
    }
    // One compare per block remembers which block last raised each lane's maximum, so the
    // commit below searches BEST_BLOCK columns instead of the whole strip.
    if constexpr (TRACKED<Score>)
      for (usize chain = 0; chain < Active; ++chain) {
        const auto improved = hn::Gt(running[chain], snapshot[chain]);
        low[chain] = hn::IfThenElse(
            improved, hn::Set(d, static_cast<Score>(block / BEST_BLOCK)), low[chain]);
        snapshot[chain] = running[chain];
      }
  }

  for (usize chain = 0; chain < Active; ++chain) {
    hn::StoreU(h[chain], d, tile_at<Score>(s.h_edge, row, chain));
    if constexpr (!Linear)
      hn::StoreU(e[chain], d, tile_at<Score>(s.e_edge, row, chain));
    s.h_diag[chain] = h_edge[chain];
    s.tracker.running[chain] = running[chain];
    s.tracker.low[chain] = low[chain];
  }
  if constexpr (TRACKED<Score>)
    interseq_commit<Active>(s, row, s.h_up);
  for (usize index = 0; index < s.edge_count; ++index) {
    const usize lane = s.edge_lanes[index];
    const usize length = s.targets[lane].size();
    best_offer(&s.best[lane],
               tile_at<Score>(s.h_up, length - s.begin - 1)[lane],
               static_cast<u32>(row),
               static_cast<u32>(length));
  }
}

// Two query rows per pass for a single chain: the second row's recurrence runs through F from
// the first row's cells, which stay in registers, so two recurrences are in flight without a
// second vector of targets. The first row reaches a tile only in local mode (`h_mid`, for the
// endpoint search), so modes that offer the right edge take the one-row pass.
template <typename Score, bool Linear, usize Chains>
HWY_INLINE void interseq_row_pair(Interseq<Score, Linear, Chains> &s, usize row) {
  using V = typename Dp<Score>::V;
  const typename Dp<Score>::D d;
  // Uniforms (see Gaps).
  const Gaps<Score> gaps = s.dp.gaps;
  const usize width = s.width;
  const Tile<Score> h_up_tile = s.h_up;
  const Tile<Score> h_mid = s.h_mid;
  const Tile<Score> f_state = s.f_state;
  const Tile<i8> profile0{
      tile_at<Score>(s.profile, s.query[row - 1].value * s.row_stride + s.begin), s.profile.pitch};
  const Tile<i8> profile1{tile_at<Score>(s.profile, s.query[row].value * s.row_stride + s.begin),
                          s.profile.pitch};
  const hn::Rebind<i8, typename Dp<Score>::D> d8;
  const hn::RebindToSigned<typename Dp<Score>::D> ds;
  const auto substitution_at = [&](Tile<i8> profile, usize column) HWY_ATTR {
    if constexpr (sizeof(Score) == 1)
      return hn::LoadU(d, tile_at<Score>(profile, column));
    else
      return hn::BitCast(d, hn::PromoteTo(ds, hn::LoadU(d8, tile_at<Score>(profile, column))));
  };
  const V h0_edge = hn::LoadU(d, tile_at<Score>(s.h_edge, row));
  const V h1_edge = hn::LoadU(d, tile_at<Score>(s.h_edge, row + 1));
  V e0 = Linear ? gap_open(gaps, h0_edge) : hn::LoadU(d, tile_at<Score>(s.e_edge, row));
  V e1 = Linear ? gap_open(gaps, h1_edge) : hn::LoadU(d, tile_at<Score>(s.e_edge, row + 1));
  V h0 = h0_edge;
  V h1 = h1_edge;
  V h_diag0 = s.h_diag[0];
  V h_diag1 = h0_edge;
  // Each row keeps its own running maximum so the rows can commit in order (see below).
  V running0 = s.tracker.running[0];
  V running1 = running0;
  V snapshot0 = running0;
  V snapshot1 = running0;
  V low0 = s.tracker.low[0];
  V low1 = low0;

  const usize block_step = TRACKED<Score> ? BEST_BLOCK : width;
  for (usize block = 0; block < width; block += block_step) {
    const usize block_end = std::min(width, block + block_step);
    HWY_UNROLL(2)
    for (usize column = block; column < block_end; ++column) {
      const V substitution0 = substitution_at(profile0, column);
      const V substitution1 = substitution_at(profile1, column);
      const V h_up = hn::LoadU(d, tile_at<Score>(h_up_tile, column));
      const V f0 = Linear ? gap_open(gaps, h_up) : hn::LoadU(d, tile_at<Score>(f_state, column));
      h0 = dp_cell(h_diag0, substitution0, e0, f0);
      e0 = gap_next<Linear>(gaps, h0, e0);
      const V f1 = gap_next<Linear>(gaps, h0, f0);
      h1 = dp_cell(h_diag1, substitution1, e1, f1);
      e1 = gap_next<Linear>(gaps, h1, e1);
      if constexpr (!Linear)
        hn::StoreU(gap_next<Linear>(gaps, h1, f1), d, tile_at<Score>(f_state, column));
      if constexpr (TRACKED<Score>) {
        hn::StoreU(h0, d, tile_at<Score>(h_mid, column));
        running0 = hn::Max(running0, h0);
        running1 = hn::Max(running1, h1);
      }
      hn::StoreU(h1, d, tile_at<Score>(h_up_tile, column));
      h_diag0 = h_up;
      h_diag1 = h0;
    }
    if constexpr (TRACKED<Score>) {
      const V index = hn::Set(d, static_cast<Score>(block / BEST_BLOCK));
      low0 = hn::IfThenElse(hn::Gt(running0, snapshot0), index, low0);
      low1 = hn::IfThenElse(hn::Gt(running1, snapshot1), index, low1);
      snapshot0 = running0;
      snapshot1 = running1;
    }
  }

  hn::StoreU(h0, d, tile_at<Score>(s.h_edge, row));
  hn::StoreU(h1, d, tile_at<Score>(s.h_edge, row + 1));
  if constexpr (!Linear) {
    hn::StoreU(e0, d, tile_at<Score>(s.e_edge, row));
    hn::StoreU(e1, d, tile_at<Score>(s.e_edge, row + 1));
  }
  s.h_diag[0] = h1_edge;
  if constexpr (TRACKED<Score>) {
    // The rows commit in order so the smaller query end wins a tie: the first row from its own
    // cells, then the second row from the cells that passed the first row's maximum.
    s.tracker.running[0] = running0;
    s.tracker.low[0] = low0;
    interseq_commit<1>(s, row, h_mid);
    s.tracker.running[0] = hn::Max(running0, running1);
    s.tracker.low[0] = low1;
    interseq_commit<1>(s, row + 1, h_up_tile);
  }
}

template <typename Score, bool Linear, usize Chains>
void interseq_strip_end(Interseq<Score, Linear, Chains> &s) {
  const bool bottom = mode_offers_bottom(s.dp.mode);
  if (!bottom && s.dp.mode != Mode::Global)
    return;
  for (usize lane = 0; lane < s.targets.size(); ++lane) {
    const usize length = s.targets[lane].size();
    const usize last = std::min(length, s.begin + s.width);
    for (usize column = s.begin + 1; column <= last; ++column)
      if (bottom || column == length)
        best_offer(&s.best[lane],
                   tile_at<Score>(s.h_up, column - s.begin - 1)[lane],
                   static_cast<u32>(s.rows),
                   static_cast<u32>(column));
  }
}

// A narrow width whose lanes mostly saturate is a wasted pass: once more than half of them
// have, the rest of the batch is left to the redo at the next width.
template <typename Score, bool Linear, usize Chains>
bool interseq_given_up(const Interseq<Score, Linear, Chains> &s) {
  return TRACKED<Score> && 2 * s.tracker.saturated_count > s.targets.size();
}

// The rows of one strip: both chains while the second still has columns, otherwise one chain,
// in pairs where the pass allows it.
template <typename Score, bool Linear, usize Chains>
void interseq_rows(Interseq<Score, Linear, Chains> &s) {
  if (Chains == 2 && s.begin < s.second_extent) {
    for (usize row = 1; row <= s.rows && !interseq_given_up(s); ++row)
      interseq_row<Chains>(s, row);
    return;
  }
  if (!mode_offers_right(s.dp.mode)) {
    usize row = 1;
    for (; row + 1 <= s.rows && !interseq_given_up(s); row += 2)
      interseq_row_pair(s, row);
    if (row <= s.rows && !interseq_given_up(s))
      interseq_row<1>(s, row);
    return;
  }
  for (usize row = 1; row <= s.rows && !interseq_given_up(s); ++row)
    interseq_row<1>(s, row);
}

template <typename Score, bool Linear, usize Chains>
HWY_NOINLINE void kernel_interseq(Seq query,
                                  Seqs targets,
                                  Scoring scoring,
                                  Mode mode,
                                  Arena *arena,
                                  std::span<AlignScore> output) {
  const ArenaTemp frame(arena);
  Interseq<Score, Linear, Chains> s =
      interseq_setup<Score, Linear, Chains>(query, targets, scoring, mode, arena);
  for (usize begin = 0; begin < s.extent && !interseq_given_up(s); begin += s.strip) {
    interseq_strip_begin(s, begin);
    interseq_rows(s);
    interseq_strip_end(s);
  }
  for (usize lane = 0; lane < targets.size(); ++lane)
    output[lane] =
        best_result(s.dp, s.best[lane], interseq_given_up(s) || s.tracker.saturated[lane]);
}

// ---------------------------------------------------------------------------
// Dispatch

// Interseq takes two vectors of targets at a time, one chain each.
template <typename Score, bool Linear>
void run_interseq(Seq query,
                  Seqs targets,
                  Scoring scoring,
                  Mode mode,
                  Arena *arena,
                  std::span<AlignScore> output) {
  const usize lanes = hn::Lanes(hn::ScalableTag<Score>{});
  for (usize first = 0; first < targets.size(); first += 2 * lanes) {
    const usize count = std::min(2 * lanes, targets.size() - first);
    const Seqs group = targets.subspan(first, count);
    const std::span<AlignScore> result = output.subspan(first, count);
    if (count > lanes)
      kernel_interseq<Score, Linear, 2>(query, group, scoring, mode, arena, result);
    else
      kernel_interseq<Score, Linear, 1>(query, group, scoring, mode, arena, result);
  }
}

template <typename Score, bool Linear>
void run_kernel(Kernel kernel,
                Seq query,
                Seqs targets,
                Scoring scoring,
                Mode mode,
                Arena *arena,
                std::span<AlignScore> output) {
  switch (kernel) {
  case Kernel::Striped:
    return kernel_striped<Score, Linear>(query, targets, scoring, mode, arena, output);
  case Kernel::Scan:
    return kernel_scan<Score, Linear>(query, targets, scoring, mode, arena, output);
  case Kernel::Antidiagonal:
    return kernel_antidiagonal<Score, Linear>(query, targets, scoring, mode, arena, output);
  case Kernel::Interseq:
    return run_interseq<Score, Linear>(query, targets, scoring, mode, arena, output);
  case Kernel::Automatic:
    break;
  }
  fatal("kernel not resolved before dispatch");
}

template <typename Score>
void run_width(Kernel kernel,
               Seq query,
               Seqs targets,
               Scoring scoring,
               Mode mode,
               Arena *arena,
               std::span<AlignScore> output) {
  if (scoring.gap_open == scoring.gap_extend)
    run_kernel<Score, true>(kernel, query, targets, scoring, mode, arena, output);
  else
    run_kernel<Score, false>(kernel, query, targets, scoring, mode, arena, output);
}

// Local mode floors at zero through the sign (see the score model); the other modes take the
// unsigned type of the same width.
void simd_score(Kernel kernel,
                bool narrow,
                Seq query,
                Seqs targets,
                Scoring scoring,
                Mode mode,
                Arena *arena,
                std::span<AlignScore> output) {
  const bool local = mode == Mode::Local;
  if (narrow && local)
    return run_width<i16>(kernel, query, targets, scoring, mode, arena, output);
  if (narrow)
    return run_width<u16>(kernel, query, targets, scoring, mode, arena, output);
  if (local)
    return run_width<i32>(kernel, query, targets, scoring, mode, arena, output);
  return run_width<u32>(kernel, query, targets, scoring, mode, arena, output);
}

// Local mode in bytes: interseq or striped, twice the lanes, every target that passes the
// ceiling redone at 16 bits by the caller.
template <bool Linear>
void run_bytes(Kernel kernel,
               Seq query,
               Seqs targets,
               Scoring scoring,
               Mode mode,
               Arena *arena,
               std::span<AlignScore> output) {
  if (kernel == Kernel::Striped)
    return kernel_striped<i8, Linear>(query, targets, scoring, mode, arena, output);
  if (kernel == Kernel::Interseq)
    return run_interseq<i8, Linear>(query, targets, scoring, mode, arena, output);
  fatal("kernel has no byte pass");
}

void simd_score_bytes(Kernel kernel,
                      Seq query,
                      Seqs targets,
                      Scoring scoring,
                      Mode mode,
                      Arena *arena,
                      std::span<AlignScore> output) {
  if (scoring.gap_open == scoring.gap_extend)
    run_bytes<true>(kernel, query, targets, scoring, mode, arena, output);
  else
    run_bytes<false>(kernel, query, targets, scoring, mode, arena, output);
}

// ---------------------------------------------------------------------------
// Trace fill: a banded antidiagonal fill backwards from the endpoint that records directions.
// The band edge needs a value no path can come from, so this fill keeps plain signed scores
// with an explicit minus infinity instead of the biased model above. In Gotoh's letters as in
// the kernels: F is the gap consuming query bases (an insertion in the CIGAR), E the gap
// consuming target bases (a deletion).

// The constants of one fill.
template <typename Score>
struct Trace {
  using D = hn::ScalableTag<Score>;
  using V = hn::Vec<D>;
  using D8 = hn::Rebind<u8, D>;
  using V8 = hn::Vec<D8>;

  Scoring scoring;
  Score neg_inf;
  V open;
  V extend;
  hn::Vec<hn::ScalableTag<i8>> table;
};

template <typename Score>
Trace<Score> trace_make(Scoring scoring) {
  // Minus infinity sits far enough above the type minimum that the few adds applied to it
  // never wrap.
  const Score neg_inf = std::is_same_v<Score, i16>
                            ? static_cast<Score>(std::numeric_limits<Score>::lowest() + 1024)
                            : static_cast<Score>(-(i32{1} << 30));
  alignas(16) i8 substitutions[16];
  std::fill_n(substitutions, 16, scoring.match);
  substitutions[0] = scoring.mismatch;
  return Trace<Score>{.scoring = scoring,
                      .neg_inf = neg_inf,
                      .open = hn::Set(typename Trace<Score>::D{}, scoring.gap_open),
                      .extend = hn::Set(typename Trace<Score>::D{}, scoring.gap_extend),
                      .table = hn::LoadDup128(hn::ScalableTag<i8>{}, substitutions)};
}

template <typename Score>
Score trace_boundary(const Trace<Score> &trace, usize position) {
  if (position == 0)
    return Score{0};
  return static_cast<Score>(trace.scoring.gap_open +
                            static_cast<i64>(position - 1) * trace.scoring.gap_extend);
}

template <typename Score>
HWY_INLINE typename Trace<Score>::V trace_substitution(const Trace<Score> &trace,
                                                       typename Trace<Score>::V8 query,
                                                       typename Trace<Score>::V8 target) {
  const typename Trace<Score>::D d;
  const hn::Rebind<i8, decltype(d)> d8;
  return hn::PromoteTo(d,
                       hn::BitCast(d8, hn::TableLookupBytes(trace.table, hn::And(query, target))));
}

struct Range {
  usize begin;
  usize end;
};

// The three antidiagonals of H and the two of E and F the fill carries, plus where it writes.
template <typename Score>
struct FillState {
  Score *h_prev2;
  Score *h_prev1;
  Score *h_next;
  Score *f_prev;
  Score *f_next;
  Score *e_prev;
  Score *e_next;
  const u8 *query_keys;
  const u8 *target_keys;
  usize pitch;
  u8 *directions;
};

HWY_INLINE isize band_origin(usize diagonal, usize band) {
  if (diagonal > band)
    return static_cast<isize>((diagonal - band + 1) / 2);
  return -static_cast<isize>((band - diagonal) / 2);
}

template <typename Score, bool Linear>
HWY_INLINE void fill_block(usize position,
                           usize target_key_begin,
                           usize direction_begin,
                           FillState<Score> &state,
                           const Trace<Score> &trace) {
  using V = typename Trace<Score>::V;
  const typename Trace<Score>::D d;
  const typename Trace<Score>::D8 d8;
  const auto query = hn::LoadU(d8, state.query_keys + position - 1);
  const auto target = hn::LoadU(d8, state.target_keys + target_key_begin);
  const V diagonal =
      hn::Add(hn::LoadU(d, state.h_prev2 + position - 1), trace_substitution(trace, query, target));
  const V f_open = hn::Add(hn::LoadU(d, state.h_prev1 + position - 1), trace.open);
  const V e_open = hn::Add(hn::LoadU(d, state.h_prev1 + position), trace.open);
  V f = f_open;
  V e = e_open;
  auto f_extends = hn::MaskFalse(d);
  auto e_extends = hn::MaskFalse(d);
  if constexpr (!Linear) {
    const V f_extend = hn::Add(hn::LoadU(d, state.f_prev + position - 1), trace.extend);
    const V e_extend = hn::Add(hn::LoadU(d, state.e_prev + position), trace.extend);
    f_extends = hn::Gt(f_extend, f_open);
    e_extends = hn::Gt(e_extend, e_open);
    f = hn::IfThenElse(f_extends, f_extend, f_open);
    e = hn::IfThenElse(e_extends, e_extend, e_open);
    hn::StoreU(f, d, state.f_next + position);
    hn::StoreU(e, d, state.e_next + position);
  }

  const auto f_wins = hn::Gt(f, diagonal);
  V h = hn::IfThenElse(f_wins, f, diagonal);
  const auto e_wins = hn::Gt(e, h);
  h = hn::IfThenElse(e_wins, e, h);
  V direction = hn::Set(d, static_cast<Score>(TRACE_DIAGONAL));
  direction = hn::IfThenElse(f_wins, hn::Set(d, static_cast<Score>(TRACE_INSERTION)), direction);
  direction = hn::IfThenElse(e_wins, hn::Set(d, static_cast<Score>(TRACE_DELETION)), direction);
  direction = hn::Or(
      direction,
      hn::IfThenElseZero(f_extends, hn::Set(d, static_cast<Score>(TRACE_INSERTION_EXTENDS))));
  direction =
      hn::Or(direction,
             hn::IfThenElseZero(e_extends, hn::Set(d, static_cast<Score>(TRACE_DELETION_EXTENDS))));
  hn::StoreU(h, d, state.h_next + position);
  hn::StoreU(hn::DemoteTo(d8, direction), d8, state.directions + direction_begin);
}

template <typename Score, bool Linear>
HWY_INLINE void fill_diagonal(Range interior,
                              usize diagonal,
                              usize target_extent,
                              FillState<Score> &state,
                              const Trace<Score> &trace) {
  const usize lanes = hn::Lanes(typename Trace<Score>::D{});
  const isize origin = band_origin(diagonal, state.pitch - 1);
  usize direction =
      diagonal * state.pitch + static_cast<usize>(static_cast<isize>(interior.begin) - origin);
  for (usize position = interior.begin; position <= interior.end;
       position += lanes, direction += lanes)
    fill_block<Score, Linear>(
        position, target_extent - (diagonal - position), direction, state, trace);
}

bool eligible_start(Mode mode, usize query, usize target, usize query_extent, usize target_extent) {
  switch (mode) {
  case Mode::Local:
    return true;
  case Mode::Global:
    return query == query_extent && target == target_extent;
  case Mode::Overlap:
    return query == query_extent || target == target_extent;
  case Mode::QueryFixed:
    return query == query_extent;
  case Mode::TargetFixed:
    return target == target_extent;
  }
  return false;
}

template <typename Score>
HWY_INLINE std::optional<usize> find_start(Mode mode,
                                           usize query_extent,
                                           usize target_extent,
                                           usize diagonal,
                                           Range active,
                                           const Score *scores,
                                           Score wanted) {
  constexpr usize NONE = std::numeric_limits<usize>::max();
  if (mode == Mode::Local) {
    const typename Trace<Score>::D d;
    const auto target = hn::Set(d, wanted);
    for (usize position = active.begin; position <= active.end; position += hn::Lanes(d)) {
      const intptr_t lane = hn::FindFirstTrue(d, hn::Eq(hn::LoadU(d, scores + position), target));
      if (lane >= 0 && position + static_cast<usize>(lane) <= active.end)
        return position + static_cast<usize>(lane);
    }
    return std::nullopt;
  }
  const usize edges[] = {query_extent, diagonal >= target_extent ? diagonal - target_extent : NONE};
  usize found = NONE;
  for (const usize position : edges) {
    const bool inside = position >= active.begin && position <= active.end;
    if (inside && scores[position] == wanted &&
        eligible_start(mode, position, diagonal - position, query_extent, target_extent))
      found = std::min(found, position);
  }
  return found == NONE ? std::nullopt : std::optional(found);
}

template <typename Score>
HWY_NOINLINE bool fill_trace_table(AlignScore endpoint,
                                   Scoring scoring,
                                   Mode mode,
                                   Arena *arena,
                                   usize pitch,
                                   const u8 *query_keys,
                                   const u8 *target_keys,
                                   TraceTable &table) {
  const usize query_extent = endpoint.query_end;
  const usize target_extent = endpoint.target_end;
  const usize diagonal_count = query_extent + target_extent + 1;
  const usize band = pitch - 1;
  const Trace<Score> trace = trace_make<Score>(scoring);
  const usize lanes = hn::Lanes(typename Trace<Score>::D{});
  const bool linear = scoring.gap_open == scoring.gap_extend;
  const usize score_values = query_extent + lanes + 1;
  const auto wanted = static_cast<Score>(endpoint.score);

  auto scores = arena_push_span<Score>(arena, (linear ? 3 : 7) * score_values);
  std::ranges::fill(scores, trace.neg_inf);
  Score *next_buffer = scores.data();
  const auto take_buffer = [&] {
    Score *buffer = next_buffer;
    next_buffer += score_values;
    return buffer;
  };
  auto directions = arena_push_span<u8>(arena, diagonal_count * pitch + lanes);
  FillState<Score> state{
      .h_prev2 = take_buffer(),
      .h_prev1 = take_buffer(),
      .h_next = take_buffer(),
      .f_prev = linear ? nullptr : take_buffer(),
      .f_next = linear ? nullptr : take_buffer(),
      .e_prev = linear ? nullptr : take_buffer(),
      .e_next = linear ? nullptr : take_buffer(),
      .query_keys = query_keys,
      .target_keys = target_keys,
      .pitch = pitch,
      .directions = directions.data(),
  };
  const auto set_cell = [&](usize position, Score score) {
    state.h_next[position] = score;
    if (!linear) {
      state.f_next[position] = trace.neg_inf;
      state.e_next[position] = trace.neg_inf;
    }
  };

  for (usize diagonal = 0; diagonal < diagonal_count; ++diagonal) {
    const usize band_begin = diagonal > band ? (diagonal - band + 1) / 2 : 0;
    const usize band_end = (diagonal + band) / 2;
    const Range active{
        std::max(diagonal > target_extent ? diagonal - target_extent : usize{0}, band_begin),
        std::min({query_extent, diagonal, band_end})};
    const Range interior{std::max<usize>(active.begin, 1),
                         diagonal == 0 ? 0 : std::min(active.end, diagonal - 1)};
    if (interior.begin <= interior.end) {
      if (linear)
        fill_diagonal<Score, true>(interior, diagonal, target_extent, state, trace);
      else
        fill_diagonal<Score, false>(interior, diagonal, target_extent, state, trace);
    }
    if (diagonal <= target_extent && diagonal <= band)
      set_cell(0, trace_boundary(trace, diagonal));
    if (diagonal <= query_extent && diagonal <= band)
      set_cell(diagonal, trace_boundary(trace, diagonal));
    if (active.begin <= active.end) {
      if (active.begin != 0)
        set_cell(active.begin - 1, trace.neg_inf);
      set_cell(active.end + 1, trace.neg_inf);
    }

    const auto start =
        find_start(mode, query_extent, target_extent, diagonal, active, state.h_next, wanted);
    if (start) {
      const isize origin = band_origin(diagonal, band);
      table = TraceTable{.cells = state.directions,
                         .pitch = pitch,
                         .cursor = diagonal * pitch +
                                   static_cast<usize>(static_cast<isize>(*start) - origin),
                         .query_span = static_cast<u32>(*start),
                         .target_span = static_cast<u32>(diagonal - *start)};
      return true;
    }

    std::swap(state.h_prev2, state.h_prev1);
    std::swap(state.h_prev1, state.h_next);
    std::swap(state.f_prev, state.f_next);
    std::swap(state.e_prev, state.e_next);
  }
  return false;
}

bool simd_trace_fill(bool narrow,
                     AlignScore endpoint,
                     Scoring scoring,
                     Mode mode,
                     Arena *arena,
                     usize pitch,
                     const u8 *query_keys,
                     const u8 *target_keys,
                     TraceTable &table) {
  if (narrow)
    return fill_trace_table<i16>(
        endpoint, scoring, mode, arena, pitch, query_keys, target_keys, table);
  return fill_trace_table<i32>(
      endpoint, scoring, mode, arena, pitch, query_keys, target_keys, table);
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {

HWY_EXPORT(simd_score);
HWY_EXPORT(simd_score_bytes);
HWY_EXPORT(simd_trace_fill);

static constexpr i32 SATURATED = SCORE_SATURATED;
static constexpr usize INITIAL_BAND = 63;

// The kernels of a batch as scored: a pinned kernel runs both passes, an automatic batch is
// planned here from its targets (see kernel_select).
static BatchKernels batch_kernels(
    Kernel kernel, Seq query, Seqs targets, Scoring scoring, Mode mode) {
  if (kernel != Kernel::Automatic)
    return BatchKernels{.wide = kernel, .bytes = kernel};
  usize extent = 0;
  usize bases = 0;
  for (const Seq target : targets) {
    extent = std::max(extent, target.size());
    bases += target.size();
  }
  return kernel_select(query.size(), targets.size(), extent, bases, scoring, mode);
}

// Lanes that passed their width's ceiling are redone at the next width, as the batch they
// are: `kernel` is the batch's planned kernel, resolved again for the subset.
static void redo_saturated(Kernel kernel,
                           bool narrow,
                           Seq query,
                           Seqs targets,
                           Scoring scoring,
                           Mode mode,
                           Arena *arena,
                           std::span<AlignScore> output) {
  std::vector<usize> saturated;
  for (usize index = 0; index < targets.size(); ++index)
    if (output[index].score == SATURATED)
      saturated.push_back(index);
  if (saturated.empty())
    return;
  std::vector<Seq> subset;
  for (const usize index : saturated)
    subset.push_back(targets[index]);
  std::vector<AlignScore> scores(saturated.size());
  score_batch_as(kernel, narrow, query, subset, scoring, mode, arena, scores);
  for (usize position = 0; position < saturated.size(); ++position)
    output[saturated[position]] = scores[position];
}

void score_batch_as(Kernel kernel,
                    bool narrow,
                    Seq query,
                    Seqs targets,
                    Scoring scoring,
                    Mode mode,
                    Arena *arena,
                    std::span<AlignScore> output) {
  const Kernel wide = batch_kernels(kernel, query, targets, scoring, mode).wide;
  HWY_DYNAMIC_DISPATCH(simd_score)(wide, narrow, query, targets, scoring, mode, arena, output);
  if (narrow)
    redo_saturated(kernel, false, query, targets, scoring, mode, arena, output);
}

void score_batch_bytes(Kernel kernel,
                       Seq query,
                       Seqs targets,
                       Scoring scoring,
                       Arena *arena,
                       std::span<AlignScore> output) {
  const Kernel bytes = batch_kernels(kernel, query, targets, scoring, Mode::Local).bytes;
  HWY_DYNAMIC_DISPATCH(simd_score_bytes)(
      bytes, query, targets, scoring, Mode::Local, arena, output);
}

void score_batch(Kernel kernel,
                 Seq query,
                 Seqs targets,
                 Scoring scoring,
                 Mode mode,
                 Arena *arena,
                 std::span<AlignScore> output,
                 ByteHint *hint) {
  usize extent = 0;
  for (const Seq target : targets)
    extent = std::max(extent, target.size());
  const bool narrow = score_fits_i16(query.size(), extent, scoring, mode);
  const BatchKernels kernels = batch_kernels(kernel, query, targets, scoring, mode);
  // Local scores of unrelated sequences fit a byte, so a local interseq or striped batch tries
  // bytes first and redoes the targets that saturated. The byte pass costs about half a 16-bit
  // pass, so it pays while fewer than half the targets saturate; a query whose batch saturates
  // more than that drops bytes for the rest of its batches through `hint`.
  const bool bytes =
      mode == Mode::Local &&
      (kernels.wide == Kernel::Interseq || kernels.wide == Kernel::Striped) && narrow &&
      (hint == nullptr || hint->state.load(std::memory_order_relaxed) != BYTES_DROPPED);
  if (bytes) {
    HWY_DYNAMIC_DISPATCH(simd_score_bytes)(
        kernels.bytes, query, targets, scoring, mode, arena, output);
    usize saturated = 0;
    for (const AlignScore &score : output)
      saturated += score.score == SATURATED;
    if (hint != nullptr)
      hint->state.store(2 * saturated > targets.size() ? BYTES_DROPPED : BYTES_KEPT,
                        std::memory_order_relaxed);
    redo_saturated(kernel, true, query, targets, scoring, mode, arena, output);
    return;
  }
  score_batch_as(kernel, narrow, query, targets, scoring, mode, arena, output);
}

// The trace fill keeps plain signed scores, so both the highest cell and the lowest gap
// intermediate must fit the width.
static bool trace_fits_i16(usize query_extent, usize target_extent, Scoring scoring) {
  const i64 shorter = static_cast<i64>(std::min(query_extent, target_extent));
  const i64 longer = static_cast<i64>(std::max(query_extent, target_extent));
  const i64 maximum = static_cast<i64>(scoring.match) * shorter;
  const i64 minimum = static_cast<i64>(scoring.mismatch) * shorter + 2 * scoring.gap_open +
                      static_cast<i64>(scoring.gap_extend) * longer;
  const i64 margin = 2 * (-scoring.mismatch - scoring.gap_open - scoring.gap_extend) + 1024;
  return maximum <= std::numeric_limits<i16>::max() &&
         minimum - margin >= std::numeric_limits<i16>::lowest();
}

static Alignment build_cigar(
    Seq query, Seq target, AlignScore endpoint, const TraceTable &table, Cigar &cigar) {
  enum class State : u8 {
    Main,
    Insertion,
    Deletion
  };
  usize query_position = table.query_span;
  usize target_position = table.target_span;
  usize diagonal = query_position + target_position;
  usize cursor = table.cursor;
  State state = State::Main;
  cigar.clear();

  while (query_position != 0 || target_position != 0) {
    u8 direction;
    if (query_position == 0)
      direction = TRACE_DELETION | (target_position > 1 ? u8{TRACE_DELETION_EXTENDS} : u8{0});
    else if (target_position == 0)
      direction = TRACE_INSERTION | (query_position > 1 ? u8{TRACE_INSERTION_EXTENDS} : u8{0});
    else
      direction = table.cells[cursor];

    if (state == State::Main && (direction & 0x3) == TRACE_DIAGONAL) {
      const Base query_base = query[endpoint.query_end - query_position];
      const Base target_base = target[endpoint.target_end - target_position];
      const bool identical = base_identical(query_base, target_base);
      cigar_push(cigar, CigarOp{1, identical ? CigarKind::Match : CigarKind::Mismatch});
      --query_position;
      --target_position;
      diagonal -= 2;
      cursor -= 2 * table.pitch;
      continue;
    }
    if (state == State::Main)
      state = (direction & 0x3) == TRACE_INSERTION ? State::Insertion : State::Deletion;

    if (state == State::Insertion) {
      cigar_push(cigar, CigarOp{1, CigarKind::Insertion});
      --query_position;
      cursor -= table.pitch + (diagonal & 1U);
      state = (direction & TRACE_INSERTION_EXTENDS) != 0 ? State::Insertion : State::Main;
    } else {
      cigar_push(cigar, CigarOp{1, CigarKind::Deletion});
      --target_position;
      cursor -= table.pitch - static_cast<usize>((diagonal & 1U) == 0);
      state = (direction & TRACE_DELETION_EXTENDS) != 0 ? State::Deletion : State::Main;
    }
    --diagonal;
  }

  return Alignment{
      .query_begin = endpoint.query_end - table.query_span,
      .query_end = endpoint.query_end,
      .target_begin = endpoint.target_end - table.target_span,
      .target_end = endpoint.target_end,
      .score = endpoint.score,
      .cigar_offset = 0,
      .cigar_count = cigar.size(),
  };
}

Alignment traceback(Seq query,
                    Seq target,
                    AlignScore endpoint,
                    Scoring scoring,
                    Mode mode,
                    Arena *arena,
                    Cigar &cigar) {
  const bool narrow = trace_fits_i16(endpoint.query_end, endpoint.target_end, scoring);
  const ArenaTemp frame(arena);
  const usize lanes = hwy::VectorBytes() / (narrow ? sizeof(i16) : sizeof(i32));
  auto keys = arena_push_span<u8>(arena, endpoint.query_end + endpoint.target_end + 2 * lanes);
  u8 *query_keys = keys.data();
  u8 *target_keys = query_keys + endpoint.query_end + lanes;
  std::ranges::fill(keys, u8{15});
  for (usize index = 0; index < endpoint.query_end; ++index)
    query_keys[index] = query[endpoint.query_end - 1 - index].value;
  for (usize index = 0; index < endpoint.target_end; ++index)
    target_keys[index] = target[index].value;

  const usize maximum_band = std::max<usize>(endpoint.query_end, endpoint.target_end);
  const usize length_difference = std::max(endpoint.query_end, endpoint.target_end) -
                                  std::min(endpoint.query_end, endpoint.target_end);
  const usize required_band = mode == Mode::Global ? length_difference : 0;
  usize requested_band = std::min(std::max({INITIAL_BAND, required_band}), maximum_band);
  for (;;) {
    const ArenaTemp attempt(arena);
    const usize pitch = align_up(requested_band + 1, lanes);
    TraceTable table;
    if (HWY_DYNAMIC_DISPATCH(simd_trace_fill)(
            narrow, endpoint, scoring, mode, arena, pitch, query_keys, target_keys, table))
      return build_cigar(query, target, endpoint, table, cigar);
    const usize band = pitch - 1;
    if (band >= maximum_band)
      fatal("traceback endpoint not found");
    requested_band = band >= (maximum_band - 1) / 2 ? maximum_band : band * 2 + 1;
  }
}

} // namespace actoralign
#endif
