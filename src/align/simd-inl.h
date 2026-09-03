#if defined(ACTORALIGN_SIMD_INL_) == defined(HWY_TARGET_TOGGLE)
#ifdef ACTORALIGN_SIMD_INL_
#undef ACTORALIGN_SIMD_INL_
#else
#define ACTORALIGN_SIMD_INL_
#endif

#include "align/internal.h"

HWY_BEFORE_NAMESPACE();
namespace actoralign::HWY_NAMESPACE {

namespace hn = hwy::HWY_NAMESPACE;

template <typename T>
using Vec = hn::Vec<hn::ScalableTag<T>>;

template <typename Score>
struct LaneOps {
  using D = hn::ScalableTag<Score>;
  using V = Vec<Score>;
  using U = hwy::MakeUnsigned<Score>;
  using DU = hn::RebindToUnsigned<D>;
  using D8 = hn::Rebind<u8, D>;
  using V8 = hn::Vec<D8>;
  using DI8 = hn::Rebind<i8, D>;
  using VI8 = hn::Vec<DI8>;
  using Profile = Vec<i8>;

  D d;
  D8 d8;
  DI8 di8;
  kernels::KernelParams<Score> params;
  V open;
  V extend;
  V neg_inf;
  V restart_floor;
  bool linear_gap;
  Profile table;
  VI8 pad_score;

  LaneOps(const ScoreScheme &scoring, AlignmentMode mode)
      : params(kernels::make_params<Score>(scoring, mode)),
        open(hn::Set(d, params.open)),
        extend(hn::Set(d, params.extend)),
        neg_inf(hn::Set(d, params.neg_inf)),
        restart_floor(hn::Set(d,
                              mode == AlignmentMode::Local ? params.origin
                                                           : std::numeric_limits<Score>::lowest())),
        linear_gap(params.open == params.extend),
        table(hn::LoadDup128(hn::ScalableTag<i8>{}, params.substitutions.data())),
        pad_score(hn::Set(di8, static_cast<i8>(params.pad_score))) {}

  [[nodiscard]] HWY_INLINE V add(V lhs, V rhs) const noexcept {
    if constexpr (std::is_same_v<Score, i16>) {
      return hn::SaturatedAdd(lhs, rhs);
    }
    return hn::Add(lhs, rhs);
  }

  [[nodiscard]] HWY_INLINE V gap(V adjacent, V previous) const noexcept {
    return hn::Max(add(adjacent, open), add(previous, extend));
  }

  [[nodiscard]] HWY_INLINE V restart(V score) const noexcept {
    if constexpr (std::is_same_v<Score, i32>) {
      return hn::Max(score, restart_floor);
    }
    return score;
  }

  [[nodiscard]] HWY_INLINE V substitution(V8 query, V8 target) const noexcept {
    const V8 indices = hn::And(query, target);
    const auto scores = hn::BitCast(di8, hn::TableLookupBytes(table, indices));
    return hn::PromoteTo(d, scores);
  }

  [[nodiscard]] HWY_INLINE V padded_substitution(V8 query, V8 target) const noexcept {
    const V8 indices = hn::And(query, target);
    auto scores = hn::BitCast(di8, hn::TableLookupBytes(table, indices));
    const auto padding = hn::Lt(hn::BitCast(di8, hn::Or(query, target)), hn::Zero(di8));
    scores = hn::IfThenElse(padding, pad_score, scores);
    return hn::PromoteTo(d, scores);
  }

  [[nodiscard]] HWY_INLINE Profile profile(const i8 *profiles, Base base) const noexcept {
    return hn::LoadDup128(hn::ScalableTag<i8>{}, profiles + static_cast<usize>(base.value) * 16);
  }

  [[nodiscard]] HWY_INLINE V profile_substitution(V8 bases, Profile profile) const noexcept {
    const auto scores = hn::BitCast(di8, hn::TableLookupBytes(profile, bases));
    return hn::PromoteTo(d, scores);
  }
};

} // namespace actoralign::HWY_NAMESPACE
HWY_AFTER_NAMESPACE();
#endif
