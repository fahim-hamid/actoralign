// floor.cpp: bare DP recurrences in the shapes of the interseq and striped kernels, to measure what
// each formulation costs on this CPU with no bookkeeping around it.
//   clang++-23 -O3 -march=znver3 -std=c++20 floor.cpp -o floor && taskset -c 9 ./floor
#include <immintrin.h>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <vector>

using V = __m256i;
static inline V ld(const void *p) { return _mm256_loadu_si256((const __m256i *)p); }
static inline void st(void *p, V v) { _mm256_storeu_si256((__m256i *)p, v); }
static inline V sx(const int8_t *p) { return _mm256_cvtepi8_epi16(_mm_loadu_si128((const __m128i *)p)); }
static inline V add(V a, V b) { return _mm256_add_epi16(a, b); }
static inline V sub(V a, V b) { return _mm256_sub_epi16(a, b); }
static inline V subus(V a, V b) { return _mm256_subs_epu16(a, b); }
static inline V mx(V a, V b) { return _mm256_max_epu16(a, b); }
static inline V mxs(V a, V b) { return _mm256_max_epi16(a, b); }
#define KEEP(v) asm volatile("" : "+x"(v))

static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
__attribute__((noinline)) static uint64_t chain(uint64_t n) {
  uint64_t x = 3;
  for (uint64_t i = 0; i < n; ++i) {
    x *= x | 1;  // imul chain, 3 cycles + or 1
    asm volatile("" : "+r"(x));
  }
  return x;
}
static double hz;

static const int LANES = 16;
static const int ROWS = 2048;

struct Inter {
  int chains, strip;
  int8_t *profile;   // 4 rows of (strip + 1) * chains * 16 bytes
  uint16_t *h_up, *f_state, *h_edge, *e_edge;
  size_t row_stride;
  std::vector<uint8_t> bases;
};
static void *alloc(size_t bytes) {
  void *p = std::aligned_alloc(4096, (bytes + 4095) / 4096 * 4096);
  std::memset(p, 0, bytes);
  return p;
}
static Inter inter_make(int chains, int strip, bool wide_profile) {
  Inter s{};
  s.chains = chains;
  s.strip = strip;
  s.row_stride = (size_t)(strip + 1) * chains * LANES * (wide_profile ? 2 : 1);
  s.profile = (int8_t *)alloc(4 * s.row_stride + 64);
  std::mt19937 rng(1);
  for (size_t i = 0; i < 4 * s.row_stride; ++i)
    if (wide_profile) s.profile[i] = (i & 1) ? 0 : (rng() & 3 ? 1 : 4);
    else s.profile[i] = rng() & 3 ? 1 : 4;
  s.h_up = (uint16_t *)alloc((size_t)strip * chains * 32 + 64);
  s.f_state = (uint16_t *)alloc((size_t)strip * chains * 32 + 64);
  s.h_edge = (uint16_t *)alloc((size_t)(ROWS + 2) * chains * 32);
  s.e_edge = (uint16_t *)alloc((size_t)(ROWS + 2) * chains * 32);
  for (int i = 0; i < ROWS + 2; ++i) s.bases.push_back(rng() & 3);
  for (size_t i = 0; i < (size_t)strip * chains * 16; ++i) s.h_up[i] = 20000, s.f_state[i] = 19000;
  for (size_t i = 0; i < (size_t)(ROWS + 2) * chains * 16; ++i) s.h_edge[i] = 20000, s.e_edge[i] = 19000;
  return s;
}

// ---- interseq shape, two chains, one row per pass -------------------------------------------
#define ROW2(NAME, CELL)                                                                         \
  __attribute__((noinline)) static void NAME(Inter &s, int row, V g, V x) {                      \
    const int8_t *prof = s.profile + s.bases[row] * s.row_stride;                                \
    uint16_t *hup = s.h_up;                                                                      \
    uint16_t *fst = s.f_state;                                                                   \
    V h[2], e[2], hd[2], run[2];                                                                 \
    for (int c = 0; c < 2; ++c) {                                                                \
      run[c] = ld(s.e_edge + c * 16);                                                            \
      h[c] = ld(s.h_edge + (row * 2 + c) * 16);                                                  \
      e[c] = ld(s.e_edge + (row * 2 + c) * 16);                                                  \
      hd[c] = ld(s.h_edge + ((row - 1) * 2 + c) * 16);                                           \
    }                                                                                            \
    _Pragma("clang loop unroll_count(2)") for (int col = 0; col < s.strip; ++col)                \
        for (int c = 0; c < 2; ++c) {                                                            \
      const V sb = sx(prof + (col * 2 + c) * 16);                                                \
      uint16_t *hp = hup + (col * 2 + c) * 16;                                                   \
      uint16_t *fp = fst + (col * 2 + c) * 16;                                                   \
      (void)fp; (void)x;                                                                         \
      const V up = ld(hp);                                                                       \
      CELL                                                                                       \
      hd[c] = up;                                                                                \
    }                                                                                            \
    for (int c = 0; c < 2; ++c) {                                                                \
      st(s.h_edge + (row * 2 + c) * 16, h[c]);                                                   \
      st(s.e_edge + (row * 2 + c) * 16, mx(e[c], run[c]));                                       \
    }                                                                                            \
  }

// current linear: e and f each opened by a saturating subtract
ROW2(il0, { const V f = subus(up, g); h[c] = mx(mx(add(hd[c], sb), e[c]), f); e[c] = subus(h[c], g); st(hp, h[c]); })
// one subtract: the two neighbours are maxed first
ROW2(il1, { const V t = subus(mx(h[c], up), g); h[c] = mx(add(hd[c], sb), t); st(hp, h[c]); })
// Y space: no gap arithmetic, one-cycle chain
ROW2(ily, { const V t = mx(add(hd[c], sb), up); h[c] = mx(t, h[c]); st(hp, h[c]); })
// current affine
ROW2(ia0, { const V f = ld(fp); h[c] = mx(mx(add(hd[c], sb), e[c]), f); const V ho = subus(h[c], g);
            e[c] = mx(ho, subus(e[c], x)); st(fp, mx(ho, subus(f, x))); st(hp, h[c]); })
// Y space affine: c = open - extend in g
ROW2(iay, { const V f = ld(fp); h[c] = mx(mx(add(hd[c], sb), e[c]), f); const V hc = sub(h[c], g);
            e[c] = mx(hc, e[c]); st(fp, mx(hc, f)); st(hp, h[c]); })

// current linear, the carried e joined last (2-cycle chain instead of 3)
ROW2(il0r, { const V f = subus(up, g); V t = mx(add(hd[c], sb), f); KEEP(t); h[c] = mx(t, e[c]); e[c] = subus(h[c], g); st(hp, h[c]); })
// plain subtracts (non-local values never reach the floor), e joined last
ROW2(il0n, { const V f = sub(up, g); V t = mx(add(hd[c], sb), f); KEEP(t); h[c] = mx(t, e[c]); e[c] = sub(h[c], g); st(hp, h[c]); })
// one plain subtract
ROW2(il1n, { V t = add(hd[c], sb); KEEP(t); const V u = sub(mx(h[c], up), g); h[c] = mx(t, u); st(hp, h[c]); })
// affine, plain subtracts
ROW2(ia0n, { const V f = ld(fp); h[c] = mx(mx(add(hd[c], sb), e[c]), f); const V ho = sub(h[c], g);
             e[c] = mx(ho, sub(e[c], x)); st(fp, mx(ho, sub(f, x))); st(hp, h[c]); })
// affine, plain subtracts, short e chain: e' = max(t - o, e - x), t the cell without e
ROW2(ia1n, { const V f = ld(fp); V t = mx(add(hd[c], sb), f); KEEP(t); h[c] = mx(t, e[c]); const V ho = sub(h[c], g);
             e[c] = mx(sub(t, g), sub(e[c], x)); st(fp, mx(ho, sub(f, x))); st(hp, h[c]); })
// local linear as now: saturating subtracts, running maximum
ROW2(ll0, { const V f = subus(up, g); h[c] = mx(mx(add(hd[c], sb), e[c]), f); e[c] = subus(h[c], g); st(hp, h[c]); run[c] = mxs(run[c], h[c]); })
// local linear, e joined last
ROW2(ll0r, { const V f = subus(up, g); V t = mx(add(hd[c], sb), f); KEEP(t); h[c] = mx(t, e[c]); e[c] = subus(h[c], g); st(hp, h[c]); run[c] = mxs(run[c], h[c]); })
// local linear, one saturating subtract
ROW2(ll1, { V t = add(hd[c], sb); KEEP(t); const V u = subus(mx(h[c], up), g); h[c] = mx(t, u); st(hp, h[c]); run[c] = mxs(run[c], h[c]); })
// local linear, plain subtracts and a max with zero
ROW2(llz, { const V f = sub(up, g); V t = mxs(mxs(add(hd[c], sb), f), _mm256_setzero_si256()); KEEP(t); h[c] = mxs(t, e[c]); e[c] = sub(h[c], g); st(hp, h[c]); run[c] = mxs(run[c], h[c]); })
// local affine as now
ROW2(la0, { const V f = ld(fp); h[c] = mx(mx(add(hd[c], sb), e[c]), f); const V ho = subus(h[c], g);
            e[c] = mx(ho, subus(e[c], x)); st(fp, mx(ho, subus(f, x))); st(hp, h[c]); run[c] = mxs(run[c], h[c]); })

// ---- interseq shape, CH chains, two rows per pass -------------------------------------------
#define PAIR(NAME, CH, CELL)                                                                     \
  __attribute__((noinline)) static void NAME(Inter &s, int row, V g, V x) {                      \
    const int8_t *prof0 = s.profile + s.bases[row] * s.row_stride;                               \
    const int8_t *prof1 = s.profile + s.bases[row + 1] * s.row_stride;                           \
    uint16_t *hup = s.h_up;                                                                      \
    uint16_t *fst = s.f_state;                                                                   \
    V h0[CH], h1[CH], e0[CH], e1[CH], hd0[CH], hd1[CH];                                          \
    for (int c = 0; c < CH; ++c) {                                                               \
      h0[c] = ld(s.h_edge + (row * CH + c) * 16);                                                \
      h1[c] = ld(s.h_edge + ((row + 1) * CH + c) * 16);                                          \
      e0[c] = ld(s.e_edge + (row * CH + c) * 16);                                                \
      e1[c] = ld(s.e_edge + ((row + 1) * CH + c) * 16);                                          \
      hd0[c] = ld(s.h_edge + ((row - 1) * CH + c) * 16);                                         \
      hd1[c] = h0[c];                                                                            \
    }                                                                                            \
    _Pragma("clang loop unroll_count(2)") for (int col = 0; col < s.strip; ++col)                \
        for (int c = 0; c < CH; ++c) {                                                           \
      const V sb0 = sx(prof0 + (col * CH + c) * 16);                                             \
      const V sb1 = sx(prof1 + (col * CH + c) * 16);                                             \
      uint16_t *hp = hup + (col * CH + c) * 16;                                                  \
      uint16_t *fp = fst + (col * CH + c) * 16;                                                  \
      (void)fp; (void)x;                                                                         \
      const V up = ld(hp);                                                                       \
      CELL                                                                                       \
    }                                                                                            \
    for (int c = 0; c < CH; ++c) {                                                               \
      st(s.h_edge + (row * CH + c) * 16, h0[c]);                                                 \
      st(s.h_edge + ((row + 1) * CH + c) * 16, h1[c]);                                           \
      st(s.e_edge + (row * CH + c) * 16, e0[c]);                                                 \
      st(s.e_edge + ((row + 1) * CH + c) * 16, e1[c]);                                           \
    }                                                                                            \
  }

#define PL0 { const V f0 = subus(up, g); const V n0 = mx(mx(add(hd0[c], sb0), e0[c]), f0); e0[c] = subus(n0, g); \
              const V n1 = mx(mx(add(hd1[c], sb1), e1[c]), e0[c]); e1[c] = subus(n1, g); st(hp, n1);             \
              hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
#define PLY { const V n0 = mx(mx(add(hd0[c], sb0), up), h0[c]); const V n1 = mx(mx(add(hd1[c], sb1), n0), h1[c]); \
              st(hp, n1); hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
#define PA0 { const V f0 = ld(fp); const V n0 = mx(mx(add(hd0[c], sb0), e0[c]), f0); const V o0 = subus(n0, g);   \
              e0[c] = mx(o0, subus(e0[c], x)); const V f1 = mx(o0, subus(f0, x));                                  \
              const V n1 = mx(mx(add(hd1[c], sb1), e1[c]), f1); const V o1 = subus(n1, g);                         \
              e1[c] = mx(o1, subus(e1[c], x)); st(fp, mx(o1, subus(f1, x))); st(hp, n1);                           \
              hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
#define PAY { const V f0 = ld(fp); const V n0 = mx(mx(add(hd0[c], sb0), e0[c]), f0); const V o0 = sub(n0, g);     \
              e0[c] = mx(o0, e0[c]); const V f1 = mx(o0, f0);                                                      \
              const V n1 = mx(mx(add(hd1[c], sb1), e1[c]), f1); const V o1 = sub(n1, g);                           \
              e1[c] = mx(o1, e1[c]); st(fp, mx(o1, f1)); st(hp, n1);                                               \
              hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
#define PL0N { const V f0 = sub(up, g); V t0 = mx(add(hd0[c], sb0), f0); KEEP(t0); const V n0 = mx(t0, e0[c]); e0[c] = sub(n0, g); \
               V t1 = mx(add(hd1[c], sb1), e0[c]); KEEP(t1); const V n1 = mx(t1, e1[c]); e1[c] = sub(n1, g); st(hp, n1);               \
               hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
#define PA0N { const V f0 = ld(fp); const V n0 = mx(mx(add(hd0[c], sb0), e0[c]), f0); const V o0 = sub(n0, g);     \
               e0[c] = mx(o0, sub(e0[c], x)); const V f1 = mx(o0, sub(f0, x));                                      \
               const V n1 = mx(mx(add(hd1[c], sb1), e1[c]), f1); const V o1 = sub(n1, g);                           \
               e1[c] = mx(o1, sub(e1[c], x)); st(fp, mx(o1, sub(f1, x))); st(hp, n1);                               \
               hd0[c] = up; hd1[c] = n0; h0[c] = n0; h1[c] = n1; }
PAIR(pl0n_2, 2, PL0N)
PAIR(pl0n_1, 1, PL0N)
PAIR(pa0n_2, 2, PA0N)
PAIR(pa0n_1, 1, PA0N)
PAIR(pl0_1, 1, PL0)
PAIR(pl0_2, 2, PL0)
PAIR(ply_1, 1, PLY)
PAIR(ply_2, 2, PLY)
PAIR(pa0_1, 1, PA0)
PAIR(pa0_2, 2, PA0)
PAIR(pay_1, 1, PAY)
PAIR(pay_2, 2, PAY)

template <typename F>
static void run_inter(const char *name, int chains, int strip, int rows_per_pass, F f) {
  Inter s = inter_make(chains, strip, false);
  const V g = _mm256_set1_epi16(2), x = _mm256_set1_epi16(1);
  double best = 1e9;
  for (int rep = 0; rep < 5; ++rep) {
    const double t0 = now();
    uint64_t vectors = 0;
    for (int pass = 0; pass < 400; ++pass)
      for (int row = 1; row + rows_per_pass <= ROWS; row += rows_per_pass) {
        f(s, row, g, x);
        vectors += (uint64_t)strip * chains * rows_per_pass;
      }
    const double t = now() - t0;
    best = std::min(best, t * hz / vectors);
  }
  std::printf("%-8s chains %d rows %d strip %3d  %5.2f cycles/vector  %5.1f GCUPS\n", name, chains, rows_per_pass, strip, best,
              LANES * hz / best / 1e9);
}

// ---- striped shape: CH targets, one column per pass over SEG segments ------------------------
struct Stripe {
  int seg;
  uint16_t *profile;  // 4 rows of seg vectors (pre-widened, as the striped kernel's profile is)
  uint16_t *h_prev[2], *h_next[2], *e_state[2];
  std::vector<uint8_t> bases;
};
static Stripe stripe_make(int seg) {
  Stripe s{};
  s.seg = seg;
  const size_t pitch = (size_t)seg * 16 + 32;
  s.profile = (uint16_t *)alloc(4 * pitch * 2);
  std::mt19937 rng(2);
  for (size_t i = 0; i < 4 * pitch; ++i) s.profile[i] = rng() & 3 ? 1 : 4;
  for (int c = 0; c < 2; ++c) {
    s.h_prev[c] = (uint16_t *)alloc(pitch * 2);
    s.h_next[c] = (uint16_t *)alloc(pitch * 2);
    s.e_state[c] = (uint16_t *)alloc(pitch * 2);
    for (size_t i = 0; i < pitch; ++i) s.h_prev[c][i] = s.h_next[c][i] = 20000, s.e_state[c][i] = 19000;
  }
  for (int i = 0; i < 4096; ++i) s.bases.push_back(rng() & 3);
  return s;
}
#define COL(NAME, CH, CELL)                                                                      \
  __attribute__((noinline)) static void NAME(Stripe &s, int column, V g, V x) {                  \
    const size_t pitch = (size_t)s.seg * 16 + 32;                                                \
    const uint16_t *row[CH];                                                                     \
    uint16_t *hp[CH], *hn[CH], *es[CH];                                                          \
    V hd[CH], f[CH];                                                                             \
    for (int c = 0; c < CH; ++c) {                                                               \
      std::swap(s.h_prev[c], s.h_next[c]);                                                       \
      hp[c] = s.h_prev[c]; hn[c] = s.h_next[c]; es[c] = s.e_state[c];                            \
      row[c] = s.profile + s.bases[(column + 17 * c) & 4095] * pitch;                            \
      hd[c] = _mm256_slli_si256(ld(hp[c] + (s.seg - 1) * 16), 2);                                \
      f[c] = _mm256_setzero_si256();                                                             \
    }                                                                                            \
    (void)x; (void)es;                                                                           \
    _Pragma("clang loop unroll_count(4)") for (int sgm = 0; sgm < s.seg; ++sgm)                  \
        for (int c = 0; c < CH; ++c) {                                                           \
      const size_t off = (size_t)sgm * 16;                                                       \
      const V left = ld(hp[c] + off);                                                            \
      const V sb = ld(row[c] + off);                                                             \
      CELL                                                                                       \
      hd[c] = left;                                                                              \
    }                                                                                            \
    for (int c = 0; c < CH; ++c) st(hn[c] + (size_t)s.seg * 16, f[c]);                           \
  }
// current linear
#define SL0 { const V e = subus(left, g); const V h = mx(mx(add(hd[c], sb), e), f[c]); st(hn[c] + off, h); f[c] = subus(h, g); }
// Y linear: f is the cell above, unchanged
#define SLY { const V t = mx(add(hd[c], sb), left); const V h = mx(t, f[c]); st(hn[c] + off, h); f[c] = h; }
// current affine: f through h (3-cycle chain)
#define SA0 { const V e = mx(subus(left, g), subus(ld(es[c] + off), x)); st(es[c] + off, e);                   \
              const V h = mx(mx(add(hd[c], sb), e), f[c]); st(hn[c] + off, h); f[c] = mx(subus(h, g), subus(f[c], x)); }
// current encoding, short chain: f' = max(t - open, f - extend), t the cell without f
#define SA1 { const V e = mx(subus(left, g), subus(ld(es[c] + off), x)); st(es[c] + off, e);                   \
              const V t = mx(add(hd[c], sb), e); st(hn[c] + off, mx(t, f[c])); f[c] = mx(subus(t, g), subus(f[c], x)); }
// Y affine: stores h - c and the next column's e; chain is one max
#define SAY { const V e = ld(es[c] + off); const V t = mx(add(hd[c], sb), e); const V tc = sub(t, g);           \
              const V hc = mx(tc, sub(f[c], g)); st(hn[c] + off, hc); st(es[c] + off, mx(hc, e)); f[c] = mx(tc, f[c]); }
#define SL0N { const V e = sub(left, g); const V h = mx(mx(add(hd[c], sb), e), f[c]); st(hn[c] + off, h); f[c] = sub(h, g); }
#define SA0N { const V e = mx(sub(left, g), sub(ld(es[c] + off), x)); st(es[c] + off, e);                        \
               const V h = mx(mx(add(hd[c], sb), e), f[c]); st(hn[c] + off, h); f[c] = mx(sub(h, g), sub(f[c], x)); }
#define SA1N { const V e = mx(sub(left, g), sub(ld(es[c] + off), x)); st(es[c] + off, e);                        \
               const V t = mx(add(hd[c], sb), e); st(hn[c] + off, mx(t, f[c])); f[c] = mx(sub(t, g), sub(f[c], x)); }
COL(sl0n_1, 1, SL0N)
COL(sl0n_2, 2, SL0N)
COL(sa0n_1, 1, SA0N)
COL(sa1n_1, 1, SA1N)
COL(sl0_1, 1, SL0)
COL(sl0_2, 2, SL0)
COL(sly_1, 1, SLY)
COL(sly_2, 2, SLY)
COL(sa0_1, 1, SA0)
COL(sa0_2, 2, SA0)
COL(sa1_1, 1, SA1)
COL(sa1_2, 2, SA1)
COL(say_1, 1, SAY)
COL(say_2, 2, SAY)

template <typename F>
static void run_stripe(const char *name, int chains, int seg, F f) {
  Stripe s = stripe_make(seg);
  const V g = _mm256_set1_epi16(2), x = _mm256_set1_epi16(1);
  double best = 1e9;
  for (int rep = 0; rep < 5; ++rep) {
    const double t0 = now();
    uint64_t vectors = 0;
    for (int column = 0; column < 400000 * 128 / seg; ++column) {
      f(s, column, g, x);
      vectors += (uint64_t)seg * chains;
    }
    const double t = now() - t0;
    best = std::min(best, t * hz / vectors);
  }
  std::printf("%-8s chains %d segments %4d      %5.2f cycles/vector  %5.1f GCUPS\n", name, chains, seg, best,
              LANES * hz / best / 1e9);
}

int main(int argc, char **argv) {
  double best = 1e9;
  for (int i = 0; i < 5; ++i) {
    const double t0 = now();
    chain(300000000);
    best = std::min(best, now() - t0);
  }
  hz = 300000000.0 * 4 / best;  // imul 3 + or 1 per iteration
  std::printf("core frequency %.3f GHz (imul chain)\n", hz / 1e9);
  if (argc > 1) {
    for (int strip : {48, 96, 144, 192, 288, 384}) {
      run_inter("il0", 2, strip, 1, il0);
      run_inter("il0n", 2, strip, 1, il0n);
      run_inter("ily", 2, strip, 1, ily);
      run_inter("pl0_2", 2, strip, 2, pl0_2);
      run_inter("ply_2", 2, strip, 2, ply_2);
      run_inter("ia0", 2, strip, 1, ia0);
      run_inter("pay_2", 2, strip, 2, pay_2);
    }
    return 0;
  }
  run_inter("il0", 2, 192, 1, il0);
  run_inter("il1", 2, 192, 1, il1);
  run_inter("ily", 2, 192, 1, ily);
  run_inter("il0r", 2, 192, 1, il0r);
  run_inter("il0n", 2, 192, 1, il0n);
  run_inter("il1n", 2, 192, 1, il1n);
  run_inter("ll0", 2, 192, 1, ll0);
  run_inter("ll0r", 2, 192, 1, ll0r);
  run_inter("ll1", 2, 192, 1, ll1);
  run_inter("llz", 2, 192, 1, llz);
  run_inter("ia0", 2, 128, 1, ia0);
  run_inter("ia0n", 2, 128, 1, ia0n);
  run_inter("ia1n", 2, 128, 1, ia1n);
  run_inter("la0", 2, 128, 1, la0);
  run_inter("iay", 2, 128, 1, iay);
  run_inter("pl0_1", 1, 384, 2, pl0_1);
  run_inter("ply_1", 1, 384, 2, ply_1);
  run_inter("pl0_2", 2, 192, 2, pl0_2);
  run_inter("pl0n_1", 1, 384, 2, pl0n_1);
  run_inter("pl0n_2", 2, 192, 2, pl0n_2);
  run_inter("ply_2", 2, 192, 2, ply_2);
  run_inter("pa0_1", 1, 256, 2, pa0_1);
  run_inter("pay_1", 1, 256, 2, pay_1);
  run_inter("pa0_2", 2, 128, 2, pa0_2);
  run_inter("pa0n_1", 1, 256, 2, pa0n_1);
  run_inter("pa0n_2", 2, 128, 2, pa0n_2);
  run_inter("pay_2", 2, 128, 2, pay_2);
  for (int seg : {128, 16}) {
    run_stripe("sl0n_1", 1, seg, sl0n_1);
    run_stripe("sl0n_2", 2, seg, sl0n_2);
    run_stripe("sa0n_1", 1, seg, sa0n_1);
    run_stripe("sa1n_1", 1, seg, sa1n_1);
    run_stripe("sl0_1", 1, seg, sl0_1);
    run_stripe("sl0_2", 2, seg, sl0_2);
    run_stripe("sly_1", 1, seg, sly_1);
    run_stripe("sly_2", 2, seg, sly_2);
    run_stripe("sa0_1", 1, seg, sa0_1);
    run_stripe("sa0_2", 2, seg, sa0_2);
    run_stripe("sa1_1", 1, seg, sa1_1);
    run_stripe("sa1_2", 2, seg, sa1_2);
    run_stripe("say_1", 1, seg, say_1);
    run_stripe("say_2", 2, seg, say_2);
  }
  return 0;
}
