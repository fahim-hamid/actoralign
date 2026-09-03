#include "align/traceback/traceback.h"

#include <algorithm>
#include <limits>
#include <type_traits>

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "align/traceback/traceback.cpp"
#include "hwy/foreach_target.h"

#include "hwy/highway.h"

#include "align/simd-inl.h"

#include "align/internal.h"
#include "hwy/per_target.h"
#include "instrument.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign {
namespace HWY_NAMESPACE {

using namespace traceback_detail;

template <typename Score>
struct FillState {
  Score *diagonal_minus_two;
  Score *diagonal_minus_one;
  Score *diagonal_current;
  Score *insertion_previous;
  Score *insertion_current;
  Score *deletion_previous;
  Score *deletion_current;
  const u8 *query_keys;
  const u8 *target_keys;
  usize pitch;
  u8 *directions;
};

HWY_INLINE isize trace_query_origin(usize diagonal, usize band) noexcept {
  if (diagonal > band) {
    return static_cast<isize>((diagonal - band + 1) / 2);
  }
  return -static_cast<isize>((band - diagonal) / 2);
}

template <typename Score, bool Linear>
HWY_INLINE typename LaneOps<Score>::V fill_block(usize query_position,
                                                 usize target_key_begin,
                                                 usize direction_begin,
                                                 FillState<Score> &state,
                                                 const LaneOps<Score> &ops) noexcept {
  const auto query = hn::LoadU(ops.d8, state.query_keys + query_position - 1);
  const auto target = hn::LoadU(ops.d8, state.target_keys + target_key_begin);
  const auto diagonal = ops.add(hn::LoadU(ops.d, state.diagonal_minus_two + query_position - 1),
                                ops.substitution(query, target));

  typename LaneOps<Score>::V insertion;
  typename LaneOps<Score>::V deletion;
  auto insertion_extends = hn::MaskFalse(ops.d);
  auto deletion_extends = hn::MaskFalse(ops.d);
  if constexpr (Linear) {
    insertion = ops.add(hn::LoadU(ops.d, state.diagonal_minus_one + query_position - 1), ops.open);
    deletion = ops.add(hn::LoadU(ops.d, state.diagonal_minus_one + query_position), ops.open);
  } else {
    const auto insertion_open =
        ops.add(hn::LoadU(ops.d, state.diagonal_minus_one + query_position - 1), ops.open);
    const auto insertion_extend =
        ops.add(hn::LoadU(ops.d, state.insertion_previous + query_position - 1), ops.extend);
    insertion_extends = hn::Gt(insertion_extend, insertion_open);
    insertion = hn::IfThenElse(insertion_extends, insertion_extend, insertion_open);

    const auto deletion_open =
        ops.add(hn::LoadU(ops.d, state.diagonal_minus_one + query_position), ops.open);
    const auto deletion_extend =
        ops.add(hn::LoadU(ops.d, state.deletion_previous + query_position), ops.extend);
    deletion_extends = hn::Gt(deletion_extend, deletion_open);
    deletion = hn::IfThenElse(deletion_extends, deletion_extend, deletion_open);
    hn::StoreU(insertion, ops.d, state.insertion_current + query_position);
    hn::StoreU(deletion, ops.d, state.deletion_current + query_position);
  }

  auto score = diagonal;
  auto direction = hn::Set(ops.d, static_cast<Score>(kDiagonal));
  const auto insertion_wins = hn::Gt(insertion, score);
  score = hn::IfThenElse(insertion_wins, insertion, score);
  direction =
      hn::IfThenElse(insertion_wins, hn::Set(ops.d, static_cast<Score>(kInsertion)), direction);
  const auto deletion_wins = hn::Gt(deletion, score);
  score = hn::IfThenElse(deletion_wins, deletion, score);
  direction =
      hn::IfThenElse(deletion_wins, hn::Set(ops.d, static_cast<Score>(kDeletion)), direction);

  if constexpr (!Linear) {
    direction = hn::Or(direction,
                       hn::IfThenElseZero(insertion_extends,
                                          hn::Set(ops.d, static_cast<Score>(kInsertionExtends))));
    direction = hn::Or(
        direction,
        hn::IfThenElseZero(deletion_extends, hn::Set(ops.d, static_cast<Score>(kDeletionExtends))));
  }
  hn::StoreU(score, ops.d, state.diagonal_current + query_position);
  hn::StoreU(hn::DemoteTo(ops.d8, direction), ops.d8, state.directions + direction_begin);
  return score;
}

template <typename Score, bool Linear, bool FindEndpoint>
HWY_INLINE usize fill_diagonal(usize query_begin,
                               usize query_end,
                               usize diagonal,
                               usize target_extent,
                               Score endpoint_score,
                               FillState<Score> &state,
                               const LaneOps<Score> &ops) noexcept {
  const usize lanes = hn::Lanes(ops.d);
  const isize origin = trace_query_origin(diagonal, state.pitch - 1);
  usize direction =
      diagonal * state.pitch + static_cast<usize>(static_cast<isize>(query_begin) - origin);
  for (usize query_position = query_begin; query_position <= query_end;
       query_position += lanes, direction += lanes) {
    const usize target_key_begin = target_extent - (diagonal - query_position);
    const auto score =
        fill_block<Score, Linear>(query_position, target_key_begin, direction, state, ops);
    if constexpr (FindEndpoint) {
      const isize lane = hn::FindFirstTrue(ops.d, hn::Eq(score, hn::Set(ops.d, endpoint_score)));
      if (lane >= 0 && query_position + static_cast<usize>(lane) <= query_end) {
        return query_position + static_cast<usize>(lane);
      }
    }
  }
  return std::numeric_limits<usize>::max();
}

template <typename Score>
HWY_NOINLINE bool fill_trace_table(SequenceView query,
                                   SequenceView target,
                                   AlignmentScore endpoint,
                                   const ScoreScheme &scoring,
                                   AlignmentMode mode,
                                   Arena &arena,
                                   TraceTable &trace,
                                   usize requested_band,
                                   const u8 *query_keys,
                                   const u8 *target_keys) {
  AA_ASSERT(endpoint.query_end <= query.size(),
            "query endpoint {} exceeds query length {}",
            endpoint.query_end,
            query.size());
  AA_ASSERT(endpoint.target_end <= target.size(),
            "target endpoint {} exceeds target length {}",
            endpoint.target_end,
            target.size());
  const usize query_extent = endpoint.query_end;
  const usize target_extent = endpoint.target_end;
  const usize diagonal_count = query_extent + target_extent + 1;
  const LaneOps<Score> ops(scoring, AlignmentMode::Global);
  const usize lanes = hn::Lanes(ops.d);
  const usize score_values = query_extent + lanes + 1;

  const auto padded = [](usize count) {
    return ((count + lanes - 1) / lanes) * lanes;
  };
  const usize pitch = padded(requested_band + 1);
  const usize band = pitch - 1;
  const usize direction_count = diagonal_count * pitch;

  const usize score_buffer_count = ops.linear_gap ? 3 : 7;
  auto score_storage = arena.allocate_span<Score>(score_buffer_count * score_values);
  Score *next_score_buffer = score_storage.data();
  const auto take_score_buffer = [&] {
    Score *buffer = next_score_buffer;
    next_score_buffer += score_values;
    return buffer;
  };
  auto directions = arena.allocate_span<u8>(direction_count + lanes);
  FillState<Score> state{
      .diagonal_minus_two = take_score_buffer(),
      .diagonal_minus_one = take_score_buffer(),
      .diagonal_current = take_score_buffer(),
      .insertion_previous = ops.linear_gap ? nullptr : take_score_buffer(),
      .insertion_current = ops.linear_gap ? nullptr : take_score_buffer(),
      .deletion_previous = ops.linear_gap ? nullptr : take_score_buffer(),
      .deletion_current = ops.linear_gap ? nullptr : take_score_buffer(),
      .query_keys = query_keys,
      .target_keys = target_keys,
      .pitch = pitch,
      .directions = directions.data(),
  };
  trace.cells = state.directions;
  trace.pitch = pitch;

  std::fill_n(state.diagonal_minus_two, score_values, ops.params.neg_inf);
  std::fill_n(state.diagonal_minus_one, score_values, ops.params.neg_inf);
  std::fill_n(state.diagonal_current, score_values, ops.params.neg_inf);
  if (!ops.linear_gap) {
    std::fill_n(state.insertion_previous, score_values, ops.params.neg_inf);
    std::fill_n(state.insertion_current, score_values, ops.params.neg_inf);
    std::fill_n(state.deletion_previous, score_values, ops.params.neg_inf);
    std::fill_n(state.deletion_current, score_values, ops.params.neg_inf);
  }
  state.diagonal_minus_two[0] = Score{0};
  if (diagonal_count > 1) {
    if (target_extent != 0) {
      state.diagonal_minus_one[0] = ops.params.boundary(1);
    }
    if (query_extent != 0) {
      state.diagonal_minus_one[1] = ops.params.boundary(1);
    }
  }

  const Score endpoint_score = static_cast<Score>(endpoint.score);
  usize found_query = std::numeric_limits<usize>::max();
  usize found_target = 0;
  const auto consider_boundary_diagonal = [&](usize diagonal) {
    if (diagonal > band) {
      return false;
    }
    const usize query_begin = diagonal > target_extent ? diagonal - target_extent : 0;
    const usize query_end = std::min(query_extent, diagonal);
    for (usize query_position = query_begin; query_position <= query_end; ++query_position) {
      const usize target_position = diagonal - query_position;
      if (query_position != 0 && target_position != 0) {
        continue;
      }
      if (eligible_endpoint(mode, query_position, target_position, query_extent, target_extent) &&
          gap_boundary(scoring, diagonal) == endpoint.score) {
        found_query = query_position;
        found_target = target_position;
        return true;
      }
    }
    return false;
  };

  if (!consider_boundary_diagonal(0) && diagonal_count > 1) {
    consider_boundary_diagonal(1);
  }

  for (usize diagonal = 2;
       found_query == std::numeric_limits<usize>::max() && diagonal < diagonal_count;
       ++diagonal) {
    const usize active_begin =
        std::max(diagonal > target_extent ? diagonal - target_extent : usize{0},
                 diagonal > band ? (diagonal - band + 1) / 2 : usize{0});
    const usize active_end = std::min({query_extent, diagonal, (diagonal + band) / 2});
    if (diagonal <= target_extent && diagonal <= band) {
      state.diagonal_current[0] = ops.params.boundary(diagonal);
      if (!ops.linear_gap) {
        state.insertion_current[0] = ops.params.neg_inf;
        state.deletion_current[0] = ops.params.neg_inf;
      }
    }
    usize query_begin = std::max<usize>(1, diagonal > target_extent ? diagonal - target_extent : 1);
    usize query_end = std::min(query_extent, diagonal - 1);
    const usize band_begin = diagonal > band ? (diagonal - band + 1) / 2 : 0;
    const usize band_end = (diagonal + band) / 2;
    query_begin = std::max(query_begin, band_begin);
    query_end = std::min(query_end, band_end);
    if (query_begin <= query_end) {
      usize local_endpoint = std::numeric_limits<usize>::max();
      if (mode == AlignmentMode::Local) {
        local_endpoint =
            ops.linear_gap
                ? fill_diagonal<Score, true, true>(
                      query_begin, query_end, diagonal, target_extent, endpoint_score, state, ops)
                : fill_diagonal<Score, false, true>(
                      query_begin, query_end, diagonal, target_extent, endpoint_score, state, ops);
      } else if (ops.linear_gap) {
        fill_diagonal<Score, true, false>(
            query_begin, query_end, diagonal, target_extent, endpoint_score, state, ops);
      } else {
        fill_diagonal<Score, false, false>(
            query_begin, query_end, diagonal, target_extent, endpoint_score, state, ops);
      }
      if (local_endpoint != std::numeric_limits<usize>::max()) {
        found_query = local_endpoint;
        found_target = diagonal - found_query;
      }
    }
    if (diagonal <= query_extent && diagonal <= band) {
      state.diagonal_current[diagonal] = ops.params.boundary(diagonal);
      if (!ops.linear_gap) {
        state.insertion_current[diagonal] = ops.params.neg_inf;
        state.deletion_current[diagonal] = ops.params.neg_inf;
      }
    }
    if (active_begin <= active_end) {
      if (active_begin != 0) {
        state.diagonal_current[active_begin - 1] = ops.params.neg_inf;
        if (!ops.linear_gap) {
          state.insertion_current[active_begin - 1] = ops.params.neg_inf;
          state.deletion_current[active_begin - 1] = ops.params.neg_inf;
        }
      }
      state.diagonal_current[active_end + 1] = ops.params.neg_inf;
      if (!ops.linear_gap) {
        state.insertion_current[active_end + 1] = ops.params.neg_inf;
        state.deletion_current[active_end + 1] = ops.params.neg_inf;
      }
    }

    usize first_edge = std::numeric_limits<usize>::max();
    usize second_edge = std::numeric_limits<usize>::max();
    if (mode == AlignmentMode::Global && diagonal == query_extent + target_extent) {
      first_edge = query_extent;
    } else {
      if ((mode == AlignmentMode::SemiGlobalQueryFixed ||
           mode == AlignmentMode::SemiGlobalOverlap) &&
          diagonal >= query_extent && diagonal - query_extent <= target_extent) {
        first_edge = query_extent;
      }
      if ((mode == AlignmentMode::SemiGlobalTargetFixed ||
           mode == AlignmentMode::SemiGlobalOverlap) &&
          diagonal >= target_extent && diagonal - target_extent <= query_extent) {
        const usize target_edge = diagonal - target_extent;
        if (target_edge < first_edge) {
          second_edge = first_edge;
          first_edge = target_edge;
        } else if (target_edge != first_edge) {
          second_edge = target_edge;
        }
      }
    }

    const auto consider_endpoint = [&](usize query_position) {
      if (query_position == std::numeric_limits<usize>::max()) {
        return false;
      }
      const usize target_position = diagonal - query_position;
      if (query_position >= active_begin && query_position <= active_end &&
          state.diagonal_current[query_position] == endpoint_score) {
        found_query = query_position;
        found_target = target_position;
        return true;
      }
      return false;
    };

    if (mode != AlignmentMode::Local && !consider_endpoint(first_edge)) {
      consider_endpoint(second_edge);
    }

    std::swap(state.diagonal_minus_two, state.diagonal_minus_one);
    std::swap(state.diagonal_minus_one, state.diagonal_current);
    std::swap(state.insertion_previous, state.insertion_current);
    std::swap(state.deletion_previous, state.deletion_current);
  }

  if (found_query == std::numeric_limits<usize>::max()) {
    return false;
  }
  const usize found_diagonal = found_query + found_target;
  const isize origin = trace_query_origin(found_diagonal, band);
  trace = TraceTable{
      .cells = state.directions,
      .pitch = pitch,
      .cursor =
          found_diagonal * pitch + static_cast<usize>(static_cast<isize>(found_query) - origin),
      .query_span = static_cast<u32>(found_query),
      .target_span = static_cast<u32>(found_target),
  };
  return true;
}

} // namespace HWY_NAMESPACE
} // namespace actoralign
HWY_AFTER_NAMESPACE();

#if HWY_ONCE
namespace actoralign {
namespace {

using namespace traceback_detail;

[[nodiscard]] TracebackStatus build_cigar(SequenceView query,
                                          SequenceView target,
                                          AlignmentScore endpoint,
                                          const TraceTable &table,
                                          Alignment &alignment,
                                          CigarSequence &cigar) {
  usize query_position = table.query_span;
  usize target_position = table.target_span;
  usize diagonal = query_position + target_position;
  usize cursor = table.cursor;
  TraceState state = TraceState::Main;
  cigar.ops.clear();

  while (query_position != 0 || target_position != 0) {
    u8 trace;
    if (query_position == 0) {
      trace = kDeletion | (target_position > 1 ? u8{kDeletionExtends} : u8{0});
    } else if (target_position == 0) {
      trace = kInsertion | (query_position > 1 ? u8{kInsertionExtends} : u8{0});
    } else {
      trace = table.cells[cursor];
    }

    if (state == TraceState::Main) {
      switch (trace & u8{0x3}) {
      case kDiagonal: {
        const Base query_base = query[endpoint.query_end - query_position];
        const Base target_base = target[endpoint.target_end - target_position];
        push_cigar_op(cigar,
                      CigarOp{1,
                              bases_identical(query_base, target_base) ? CigarKind::Match
                                                                       : CigarKind::Mismatch});
        --query_position;
        --target_position;
        diagonal -= 2;
        cursor -= 2 * table.pitch;
        continue;
      }
      case kInsertion:
        state = TraceState::Insertion;
        break;
      case kDeletion:
        state = TraceState::Deletion;
        break;
      default:
        cigar.ops.clear();
        return TracebackStatus::InvalidPath;
      }
    }

    if (state == TraceState::Insertion) {
      if (query_position == 0) {
        cigar.ops.clear();
        return TracebackStatus::InvalidPath;
      }
      push_cigar_op(cigar, CigarOp{1, CigarKind::Insertion});
      --query_position;
      cursor -= table.pitch + (diagonal & 1U);
      --diagonal;
      state = (trace & kInsertionExtends) != 0 ? TraceState::Insertion : TraceState::Main;
    } else {
      if (target_position == 0) {
        cigar.ops.clear();
        return TracebackStatus::InvalidPath;
      }
      push_cigar_op(cigar, CigarOp{1, CigarKind::Deletion});
      --target_position;
      cursor -= table.pitch - static_cast<usize>((diagonal & 1U) == 0);
      --diagonal;
      state = (trace & kDeletionExtends) != 0 ? TraceState::Deletion : TraceState::Main;
    }
  }

  alignment = Alignment{
      .query_begin = endpoint.query_end - table.query_span,
      .query_end = endpoint.query_end,
      .target_begin = endpoint.target_end - table.target_span,
      .target_end = endpoint.target_end,
      .score = endpoint.score,
      .cigar_offset = 0,
      .cigar_count = cigar.ops.size(),
  };
  return TracebackStatus::Ok;
}

template <typename Score>
[[nodiscard]] TracebackStatus traceback_width(SequenceView query,
                                              SequenceView target,
                                              AlignmentScore endpoint,
                                              const ScoreScheme &scoring,
                                              AlignmentMode mode,
                                              Arena &arena,
                                              Alignment &alignment,
                                              CigarSequence &cigar) {
  static_assert(std::is_same_v<Score, i16> || std::is_same_v<Score, i32>);
  if constexpr (std::is_same_v<Score, i16>) {
    const i64 maximum = static_cast<i64>(std::max<i32>(0, scoring.match)) *
                        std::min(endpoint.query_end, endpoint.target_end);
    const i64 minimum_per_step =
        std::min<i32>({0, scoring.mismatch, scoring.gap_open, scoring.gap_extend});
    const i64 minimum =
        minimum_per_step * (static_cast<i64>(endpoint.query_end) + endpoint.target_end);
    if (maximum > std::numeric_limits<i16>::max() || minimum < std::numeric_limits<i16>::lowest()) {
      return traceback_width<i32>(query, target, endpoint, scoring, mode, arena, alignment, cigar);
    }
  }

  HWY_EXPORT_T(FillTraceTable, fill_trace_table<Score>);
  const ArenaFrame frame(arena);
  const usize lanes = hwy::VectorBytes() / sizeof(Score);
  auto keys = arena.allocate_span<u8>(endpoint.query_end + lanes + endpoint.target_end + lanes);
  u8 *query_keys = keys.data();
  u8 *target_keys = query_keys + endpoint.query_end + lanes;
  std::fill_n(query_keys, endpoint.query_end + lanes, kernels::kQueryPadKey);
  std::fill_n(target_keys, endpoint.target_end + lanes, kernels::kTargetPadKey);
  for (usize index = 0; index < endpoint.query_end; ++index) {
    query_keys[index] = kernels::query_key(query[endpoint.query_end - 1 - index]);
  }
  for (usize index = 0; index < endpoint.target_end; ++index) {
    target_keys[index] = kernels::target_key(target[index]);
  }
  const usize maximum_band = std::max<usize>(endpoint.query_end, endpoint.target_end);
  usize required_band = 0;
  if (mode == AlignmentMode::Global) {
    const usize difference = endpoint.query_end > endpoint.target_end
                                 ? endpoint.query_end - endpoint.target_end
                                 : endpoint.target_end - endpoint.query_end;
    required_band = difference;
  }
  constexpr usize initial_band = 63;
  usize requested_band = std::min(std::max({usize{1}, initial_band, required_band}), maximum_band);

  for (;;) {
    const ArenaFrame attempt_frame(arena);
    TraceTable trace{};
    bool found;
    {
      AA_TIME(TracebackDp);
      AA_COUNT(TracebackAttempts, 1);
      found = HWY_DYNAMIC_DISPATCH_T(FillTraceTable)(query,
                                                     target,
                                                     endpoint,
                                                     scoring,
                                                     mode,
                                                     arena,
                                                     trace,
                                                     requested_band,
                                                     query_keys,
                                                     target_keys);
    }
    if (found) {
      AA_TIME(Cigar);
      const TracebackStatus status = build_cigar(query, target, endpoint, trace, alignment, cigar);
      return status;
    }
    const usize band = trace.pitch - 1;
    if (band >= maximum_band) {
      cigar.ops.clear();
      return TracebackStatus::EndpointNotFound;
    }
    requested_band = band >= (maximum_band - 1) / 2 ? maximum_band : band * 2 + 1;
  }
}

} // namespace

TracebackStatus traceback(SequenceView query,
                          SequenceView target,
                          AlignmentScore endpoint,
                          const ScoreScheme &scoring,
                          AlignmentMode mode,
                          Arena &arena,
                          Alignment &alignment,
                          CigarSequence &cigar) {
  AA_TIME(Traceback);
  return traceback_width<i16>(query, target, endpoint, scoring, mode, arena, alignment, cigar);
}

} // namespace actoralign
#endif
