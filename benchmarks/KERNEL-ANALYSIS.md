# Kernel analysis, 2026-10-12

One Zen 3 core (EPYC 7513, 3.65 GHz, AVX2), `uniform_2048`, i16, the pinned working tree.
Measurements: `benchmark.py counters` (host `perf stat -C`), `asm.py` loop listings with
llvm-mca znver3, `benchmark.py kernels` throughput. One vector is 16 cells.

## Per-kernel numbers

| kernel / mode / gaps | GCUPS | cycles/vector | instr/vector | IPC | FP0 FP1 FP2 FP3 % | FP uops/vector | loads/vector | stores/vector | reg-file stall % | branch miss /1000 v |
|---|---|---|---|---|---|---|---|---|---|---|
| interseq global linear | 28.3 | 2.06 | 10.4 | 5.04 | 84 85 85 84 | 7.0 | 2.0 | 1.0 | 12 | 0.2 |
| interseq global affine | 19.0 | 3.08 | 15.0 | 4.88 | 80 81 81 80 | 9.9 | 3.0 | 2.0 | 13 | 0.3 |
| interseq local linear | 20.4 | 2.87 | 13.2 | 4.61 | 80 82 62 60 | 8.2 | 2.7 | 1.1 | 12 | 8.8 |
| interseq local affine | 15.3 | 3.81 | 17.7 | 4.64 | 84 85 63 61 | 11.1 | 3.6 | 2.1 | 7 | 6.3 |
| striped global linear | 22.0 | 2.66 | 8.4 | 3.15 | 54 54 54 53 | 5.7 | 2.6 | 1.2 | 31 | 7.1 |
| striped global affine | 10.0 | 5.86 | 24.4 | 4.16 | 59 59 59 59 | 13.8 | 4.5 | 3.2 | 16 | 15.7 |
| striped local linear | 15.2 | 3.85 | 12.0 | 3.11 | 55 50 41 36 | 7.0 | 2.8 | 1.1 | 19 | 17.0 |
| striped local affine | 12.0 | 4.87 | 19.2 | 3.95 | 74 77 48 50 | 12.1 | 3.8 | 2.4 | 17 | 14.7 |
| antidiagonal global linear | 15.9 | 3.68 | 13.0 | 3.53 | 59 69 66 54 | 9.2 | 5.5 | 1.1 | 4 | 1.3 |
| antidiagonal global affine | 11.0 | 5.29 | 19.5 | 3.68 | 60 67 64 56 | 13.1 | 7.5 | 3.1 | 4 | 3.1 |
| antidiagonal local linear | 12.1 | 4.84 | 18.2 | 3.77 | 63 69 52 38 | 10.7 | 5.9 | 1.2 | 13 | 17.3 |
| antidiagonal local affine | 9.7 | 6.05 | 26.5 | 4.38 | 70 76 52 44 | 14.6 | 7.8 | 3.3 | 16 | 12.0 |
| scan global linear | 10.8 | 5.43 | 18.5 | 3.40 | 45 57 52 39 | 10.4 | 5.4 | 2.1 | 16 | 0.4 |
| scan global affine | 7.8 | 7.50 | 25.4 | 3.39 | 52 61 57 48 | 16.4 | 6.4 | 3.1 | 13 | 0.5 |
| scan local linear | 9.3 | 6.28 | 20.7 | 3.30 | 52 59 45 33 | 11.9 | 3.8 | 2.2 | 12 | 9.9 |
| scan local affine | 7.2 | 8.14 | 28.0 | 3.45 | 63 67 48 39 | 17.7 | 4.9 | 3.2 | 13 | 6.0 |

Machine limits per cycle: 4 FP pipes (saturating integer ops and `vpmaxsw` only on FP0/FP1 in
practice, shuffles on FP1/FP2), 6-wide dispatch, 2 loads + 1 store of 256 bits, 16 ymm
registers, 160-entry FP register file.

## What binds each kernel

**interseq, non-local.** Pipe-bound. All four FP pipes at 84 % with 7.0 uops per vector, IPC
5.0. The loop is 10 instructions per vector: shuffle lookup, `vpmaddubsw` widen, north load,
three adds, two maxes, one store, loop overhead. The absolute floor for this op count is
7.0 / 4 = 1.75 cycles per vector; it runs at 2.06. Nothing is left to schedule; only fewer
uops help.

**interseq, local.** Same loop plus two unsigned saturating subtracts (the gap floors) and
the running-maximum `vpmaxsw`. Those sit on FP0/FP1, which read 81 % while FP2/FP3 read 61 %.
Branch misses at 9 per 1000 vectors come from the slow path that fires when a lane's maximum
rises.

**striped.** Latency-bound, not pipe-bound. Pipes at 54 %, IPC 3.1, and 31 % of cycles stalled
on the FP register file in global linear: the in-column chain `score = max(., insertion)` then
`insertion = score + open` is a 2-cycle recurrence per segment, so one column of 8 segments
cannot finish in under 16 cycles whatever the width. llvm-mca marks the loop 98 % dependency-bound.
Affine adds the lazy-F passes: 24 instructions per vector against 14 for the main loop, and
16 branch misses per 1000 vectors from their exits.

**antidiagonal.** Load-bound. 5.5 to 7.8 loads per vector, and three of them (`west`,
`northwest`, affine `query_gap - 1`) are offset by one lane, so each is a split load that costs
two load slots: about 8 slots per vector against the 2 per cycle the core sustains, which is the
3.7 to 6 cycles measured. Peeling the edge blocks removed the mask work, so the interior loop is
clean; the loads are now the whole story.

**scan.** Three passes per column and two of them are serial chains. The main pass is fine
(7 uops, independent segments). The prefix step is 4 log-steps per column, cheap. The second
pass carries `carry = gap(score, carry)` segment to segment, the same 2-cycle chain as striped,
and the compiler if-converted the bottom-lane `ExtractLane` into a vector spill to the stack,
a scalar reload and a scalar store on every segment (`scan_*_2` listings: 12 stores per 4
vectors where 4 are needed). Pipes at 50 %, IPC 3.4.

## Improvements, ranked by expected gain per change

| # | kernel | change | expected |
|---|---|---|---|
| 1 | antidiagonal | Load the three neighbour vectors aligned and build the one-lane-shifted operands with `vpalignr` from the adjacent block (needs ascending block order with the overwritten cell carried in a register, or an aligned load of the lower block). 5 split loads become 4 aligned loads plus 2 shuffles on the half-idle FP1/FP2. | global linear 15.9 to about 25, affine 11 to about 16 |
| 2 | striped, scan | Interleave two targets per pass, as interseq interleaves two 16-lane chains: the two in-column chains are independent, so the 2-cycle recurrence overlaps. Profile is shared (same query). Register budget: about 6 live vectors per target. | striped global linear 22 to about 30, affine 10 to about 14; scan 10.8 to about 16 |
| 3 | all local kernels | Floor only one gap term per cell: the cell maximum needs a single non-negative operand to be floored, so keep the unsigned saturating subtract on the vertical term and use plain adds for the horizontal chain. Gap states stay bounded because each is a max against a fresh finite term. Moves one or two uops per vector off FP0/FP1. | local linear 20.4 to about 23, local affine 15.3 to about 17 |
| 4 | scan | Split the second pass at the bottom segment so the `ExtractLane` runs once per column instead of a spill, reload and store per segment. | scan +10 to 15 % |
| 5 | interseq linear | Store `score + open` as the north row instead of `score` and fold `-open` into the lookup table, so the next row's `up` needs no add. Removes 1 of 7 FP uops. | global linear 28.3 to about 31 |
| 6 | scan | The non-local main pass reads the `open` constant from the stack as a folded memory operand twice per segment (2 of its 4 loads per vector); keep it in a register. | scan non-local about 5 % |

Not worth doing: unroll changes (measured), hoisting constants into registers (measured, loses),
a third interseq chain (pipe-bound already).

## Stack traffic

Counted as `%rsp`-relative memory operands in the Linux clang-23 build (`asm.py` earlier also
counted `%rbp`, which these kernels use as an ordinary array base, so its older "spills" numbers
were wrong). Every hot DP loop is spill-free: interseq (both chain counts, all four cells),
striped main pass, antidiagonal, scan main pass in local mode. Stack traffic exists in three
places only:

- scan second pass: the if-converted `ExtractLane` (one vector store, one scalar reload, one
  scalar store per segment), item 4 above;
- scan non-local main pass: the `open` constant as a folded memory operand, item 6;
- cold prologue loops (key packing, boundary fills), irrelevant.

The GapOps change on 2026-10-12 is what removed the last hot-loop spills: interseq affine had
been reloading `open` and `extend` from the stack once per vector pair, which is the +8 % that
change produced on global interseq. The arithmetic-bound reading of interseq (84 % on all four
FP pipes) therefore stands.

## How much is left

The minimum work for one 16-cell vector of linear Smith-Waterman on AVX2 is about 5 FP uops
(lookup, substitution add, two gap adds, two maxes, with the widen folded away), so the
instruction-throughput ceiling is 1.25 cycles per vector, 47 GCUPS per core at 3.65 GHz.
interseq global linear is at 60 % of that and at 85 % of its own op count's ceiling. Affine
needs about 8 uops, ceiling 29 GCUPS, interseq is at 65 %.

Realistic end state after items 1 to 5: interseq 31 / 22 / 23 / 17, striped 30 / 14 / 20 / 15,
antidiagonal 25 / 16 / 19 / 13, scan 16 / 11 / 13 / 10 (global linear / global affine / local
linear / local affine). Beyond that the only levers are fewer uops per cell, which means a
different formulation (8-bit lanes for short scores, or AVX-512 lanes) rather than scheduling.

## Measurement notes

The counters command previously left bench processes alive on the pinned core between cases
(the cleanup pattern was a regex that never matched), so earlier pipe tables that showed near
identical counts across different kernels were mixtures. Fixed on 2026-10-12; this table is from
the fixed run.

## Outcome of the ranked items (same day)

| item | result | kept |
|---|---|---|
| 1 antidiagonal aligned loads | Storing each block twice so the shifted loads never split a line: global linear +5 %, affine and local −9 to −12 %, 8192 nt −20 to −30 % (store port and L1 footprint). Reverted. The split loads are the cheaper evil. | no |
| 2 striped two targets per pass | global linear 22.0 → 29.4, local linear 15.2 → 17.7. Affine lost 9–21 % because two sets of gap state plus the profile leave L1, so pairs apply to linear gaps only. | linear only |
| 2 scan two targets | not done; scan is never the planner's choice. | — |
| 3 one floored gap term per cell | correct and simpler to reason about, but no measurable change on any kernel: the saturating subtracts were not the binding constraint after the two-chain change. | yes |
| 4 scan extract split | removed the per-segment spill, no measurable change (the serial carry chain dominates). | yes |
| 5 interseq north = score + open | needs the lookup table biased by −open, which only fits when match − open ≤ 127, and in local mode the rescan can no longer invert the stored value, so it would help non-local only at the price of a scoring restriction. Not done. | — |

Numbers after the batch (one core, uniform_2048, GCUPS; global linear / global affine / local
linear / local affine): interseq 27.4 / 19.0 / 20.1 / 15.3, striped 29.4 / 9.8 / 17.7 / 11.6,
antidiagonal 16.0 / 10.7 / 12.2 / 9.7, scan 10.7 / 7.8 / 9.2 / 7.1. Striped now leads global
linear and every linear cell of `skewed_lengths` (21.8 and 16.1 against interseq 14.7 and
12.8), which `kernel_select` does not yet know.

## Structure (2026-10-12)

`simd.cpp` is 1,700 lines: four production kernels (striped 203, scan 176, antidiagonal 171,
interseq 243), the scalar oracle (75), the banded trace fill (230), shared pieces (`Params`,
`LaneOps`, `GapOps`, `update_stripe_best`, `finish`, 250) and dispatch (100). Four ways exist to
produce a substitution score (striped's Score profile arrays, scan's byte profile, antidiagonal's
And-and-lookup, interseq's wide lookup), and every kernel keeps its own endpoint bookkeeping.

Measured on uniform_2048 and skewed_lengths, striped beats antidiagonal in seven of eight cells
and scan in all eight; antidiagonal's one win is global affine at 11.0 against 9.8. Interseq wins
affine and local linear when batches are full; striped wins global linear always and every linear
cell under length skew.

Proposed macro changes, simplest first:

1. Drop scan and antidiagonal from production. Two kernels remain, interseq for full batches and
   striped for everything else (single targets, length skew, global linear). Removes about 350
   lines plus their planner branches; the paper keeps their numbers from this document.
2. Planner by measured strengths: linear non-local and skewed batches to striped, affine and local
   full batches to interseq, occupancy threshold as now. Expected end-to-end gain on skewed
   inputs 30 to 50 % since those currently run interseq at half its full-batch rate.
3. One lookup: striped switches to the byte table (`profile_substitution_wide`), deleting the
   Score profile arrays and the used-symbol bookkeeping (about 40 lines). Costs two FP ops per
   segment where a load was; striped is latency-bound, so neutral or slightly positive.
4. One endpoint tracker: a small struct holding anywhere, query_edge, target_edge and corner with
   two methods (note bottom, note right) replaces the per-kernel copies and `finish`.
5. One width path: i32 uses the same 16-bit-key lookup widened once more, so `make_profiles`
   and `profile_substitution` go away and `WIDE_KEYS` disappears.

Not proposed: merging striped and interseq (different layouts, both needed), row-blocking
striped to enable affine pairs (gains stay below interseq), i8 lanes (scores exceed 255 for
anything over 127 nt), and anything AVX-512.

## Rewrite outcome (2026-10-13)

`src/simd.cpp` was rewritten to the agreed shape: `Dp` (mode, scoring, bias, ceiling, gap
magnitudes, byte table) plus free one-line helpers, one `Best` endpoint tracker, mode as runtime
data, templates on Score, Linear and Chains only. Items 1, 2 and 4 above landed; item 5 landed
for interseq and antidiagonal; item 3 was measured and reverted. Gate: 0 failures on
uniform_2048, identity_99, query_short, occupancy and skewed_lengths for every kernel and width.

Score model that survived measurement: local mode runs on signed scores (bias 0), every other
mode on unsigned scores biased by the lower bound `mismatch*shorter + 2*open + extend*longer`.
Every gap is an unsigned saturating subtraction, so in local mode the gap terms floor at zero and
a negative diagonal term loses the signed max (the Smith-Waterman restart costs nothing), and in
the other modes no term can go negative, so the unsigned max is exact over the full 65535 range.
Only the signed instantiations track a per-cell maximum (`TRACKED<Score>`); the planner's fit
check (`max - min <= 65535 - match`) makes saturation impossible elsewhere.

Three variants were measured and rejected on the way, all gate-clean:

| variant | cost | why rejected |
|---|---|---|
| signed, floor at 0, every mode | range halves to 32767 | 8192 nt global pairs fell to i32: long_uniform global 2 to 4x slower |
| unsigned, every mode | wraps | local restart cell 0 plus a mismatch wraps to 65535 |
| Farrar shift (lookup gives s+128, one saturating sub per cell) | +1 op per cell | 10 to 17 % on every linear loop by llvm-mca |

Two regressions were found with `asm.py` on the offline AVX2 build, not by reasoning:

- Striped and scan lost the precomputed query profile (item 3): the byte-table lookup is two FP
  ops per segment where a folded load was. Global linear striped fell from 30.1 to 18.8 GCUPS.
  Profiles are back; the shuffle lookup serves interseq (lanes are targets) and antidiagonal.
- Gap constants read from `dp` were reloaded after every store (8 extra loads per striped
  iteration): `dp`'s address escapes and the intrinsics' stores may alias it. Kernels now copy
  `dp.gaps` into a local `Gaps` that only inlined helpers touch; loops are back to the earlier
  counts (striped edge linear 59 instructions and 12.0 cycles per 8 vectors, interseq two-chain
  edge linear 41 and 6.8 per 4, zero spills).

GCUPS, one Zen 3 core, cpu 9, 3 repetitions, before the rewrite / after:

| case | interseq | striped | scan | antidiagonal |
|---|---|---|---|---|
| uniform_2048 global linear | 27.5 / 26.8 | 30.1 / 28.1 | 10.7 / 11.5 | 15.0 / 15.1 |
| uniform_2048 global affine | 18.8 / 18.2 | 8.5 / 9.1 | 7.5 / 8.0 | 10.4 / 10.3 |
| uniform_2048 local linear | 20.3 / 20.5 | 17.5 / 17.0 | 9.3 / 9.8 | 10.6 / 11.9 |
| uniform_2048 local affine | 15.3 / 15.2 | 10.1 / 11.5 | 7.1 / 7.5 | 9.0 / 9.2 |
| long_uniform global linear | 9.7 / 9.9 | 19.2 / 18.8 | 10.8 / 11.6 | 15.2 / 14.0 |
| long_uniform global affine | 7.2 / 7.1 | 8.0 / 8.2 | 7.5 / 8.1 | 8.7 / 8.3 |
| skewed_lengths global linear | 14.8 / 14.7 | 21.8 / 21.7 | 10.2 / 10.9 | 15.0 / 14.8 |
| skewed_lengths local affine | 9.3 / 9.3 | 11.2 / 11.1 | 7.1 / 7.4 | 8.8 / 8.6 |

Within run-to-run noise everywhere; scan gained 5 to 10 % from the unsigned prefix pass (one
saturating subtraction instead of a clamped saturating add). The planner now routes dense affine
and local batches to interseq and everything else to striped; scan and antidiagonal stay
selectable through `--kernel` for the comparison.

## Restructure (2026-10-22)

The kernels were reshaped to read like a compute shader: uniforms, buffers addressed by
coordinates, a straight-line per-work-item body, and named cross-lane fixups.

- One recurrence body. `dp_cell(diagonal, substitution, e, f)` and
  `gap_next<Linear>(gaps, h, passing)` are Gotoh's three lines; every kernel's inner loop is
  now the same seven statements (load neighbours, `e`, `h`, store, `track`, `f`, carry) over its
  own geometry. The only `if constexpr (Linear)` left in a body is whether the affine state
  buffer exists.
- One vocabulary. `h`, `e` (gap along the target) and `f` (gap along the query) everywhere;
  buffers are `h_prev`, `h_next`, `e_state`, `f_state`, `h_edge`.
- Three visible stages per kernel. A data struct (`Striped`, `Scan`, `Antidiagonal`,
  `Interseq`), `*_setup`, a body (`striped_column<Chains>`, `scan_column`,
  `antidiagonal_step`, `interseq_row<Active>`), `*_finish`, and a `kernel_*` that is only the
  dispatch. Lazy-F, the scan prefix and the local-endpoint search are named functions.
- Buffers are `Tile<T>` read and written through `tile_at<Score>(tile, index, chain)`.
- `Chains` is the one name for instances run in lockstep (striped target pairs, interseq
  vectors).
- The scalar i64 oracle is gone. Under clang on x86 it made the validation gate take 45
  minutes; the gate now takes 14. References are cross-layout at 32 bits, where nothing can
  saturate: interseq checks striped, striped checks scan, antidiagonal and the libraries. The
  same rule holds in the unit tests and the end-to-end test. `Kernel::Scalar` no longer
  exists; the A1 speedup baseline is scan.

Two codegen rules came out of it, both caught by `asm.py` rather than by reading:

1. A body must copy every uniform it reads out of the kernel's state struct into locals
   (`gaps`, tiles, `begin`, `width`). The struct's address escapes to the setup and finish
   functions, the intrinsics' stores may alias it, and every field reloads after every store:
   24 to 44 extra loads per interseq iteration, 8 per striped iteration, before the copies.
2. The lane count never travels as a runtime value into a body. `hn::Lanes(d)` is a constant of
   the target; through `s.lanes` the segment offsets stopped folding into immediates (striped
   ran out of general registers, 15 spills) and antidiagonal paid two integer divisions per
   diagonal (20 % on global linear).

With both applied the loops are instruction-for-instruction the pre-restructure ones: striped
edge linear 59 instructions and 12.0 cycles per 8 vectors, interseq two-chain edge linear 41
and 6.8 per 4, antidiagonal 15 and 3.0 per block, scan 16 and 3.0, zero spills.

GCUPS, one Zen 3 core, cpu 9, 3 repetitions, before the restructure / after:

| case | interseq | striped | scan | antidiagonal |
|---|---|---|---|---|
| uniform_2048 global linear | 26.8 / 26.2 | 28.1 / 27.4 | 11.5 / 10.7 | 15.1 / 15.2 |
| uniform_2048 global affine | 18.2 / 18.0 | 9.1 / 9.0 | 8.0 / 7.6 | 10.3 / 10.5 |
| uniform_2048 local linear | 20.5 / 19.6 | 17.0 / 16.9 | 9.8 / 9.3 | 11.9 / 11.6 |
| uniform_2048 local affine | 15.2 / 14.4 | 11.5 / 11.7 | 7.5 / 7.1 | 9.2 / 9.3 |
| long_uniform global linear | 9.9 / 10.1 | 18.8 / 18.5 | 11.6 / 10.8 | 14.0 / 14.0 |
| skewed_lengths global linear | 14.7 / 14.6 | 21.7 / 21.8 | 10.9 / 10.0 | 14.8 / 14.7 |
| skewed_lengths local affine | 9.3 / 8.8 | 11.1 / 11.3 | 7.4 / 6.9 | 8.6 / 8.7 |

Within noise except two consistent small losses over two runs: interseq local (4 to 5 %) and
scan (5 to 7 %). The interseq local loop has one more instruction than before (45 against 44);
the scan body is identical by count, so its loss sits outside the leaf loop (the per-column
`scan_column` call now copies its uniforms and re-derives the row pointer). Both are candidates
for the next pass; neither changes the planner's choices.

Line count: `simd.cpp` is 1,990 lines, up from 1,550. The kernels did not shrink: the state
structs, setup functions and designated initialisers cost what the inlined lambdas saved. The
gain is where a reader finds the math: each body is 30 to 40 lines and the dispatch 20.

## Performance pass (2026-10-22 to 27)

Each item below was measured on one Zen 3 core (cpu 9, 3 repetitions) and gate-clean against the
cross-layout 32-bit references before it was kept. Rejected variants are listed with their numbers.

1. **Interseq target profile.** One stream of byte scores per query base over the batch, widened
   on load (`vpmovsxbw`, shuffle pipe), replaces the per-cell shuffle and multiply-add: the body
   drops from 41 to 32 instructions per 4 vectors (6.8 to 6.0 cycles by llvm-mca). uniform_2048
   global linear 26.2 to 30.9, local linear 19.6 to 22.4, global affine 18.0 to 20.0. Profile rows
   sit one column apart from a multiple of the row length so the four base rows do not share L1
   sets. A 16-bit profile was measured first: the same gain at 2048 and nothing at 8192, so the
   byte form stayed for its half footprint.
2. **"Interseq is slow on long sequences" was a dataset-shape effect.** Throughput fell with
   length at a fixed per-strip working set (2048: 30.9, 4096: 22.7, 8192: 11.5). Counters showed
   2.3x the instructions per cell, not misses; `perf record` by address resolved the hot loop to
   `kernel_interseq<..., 1>`: long_uniform has 8 targets and uniform_4096 16, so one chain ran
   with no second recurrence in flight (and half the lanes padded at 8192). Fix:
   `interseq_row_pair` runs two query rows per pass when a single chain is active, the second
   row's recurrence going through F from the first row's cells in registers. 30 instructions and
   6.0 cycles per 4 vectors, half the tile traffic of two chains. uniform_4096 global linear 22.7
   to 33.2, global affine 15.3 to 20.6; long_uniform 11.5 to 16.8 with half the lanes padded.
   Modes that offer the right edge keep the one-row pass (the first row never reaches a tile),
   as does local mode.
3. **Striped row blocks.** Query rows are processed in blocks of STRIPED_BLOCK_ROWS (2048) so the
   stripes stay in L1 for long queries, with the bottom row carried per column as in scan. The F
   leaving a block's bottom row is exact: it is the last lane of the lane prefix (`stripe_prefix`,
   now shared with scan) over the F each lane computed from its own rows in the main pass, since
   any correction lazy-F applies inside the last lane is a continuation of the same chain. Two
   traps on the way, both found by measurement: a per-target O(extent) boundary fill (35 % on
   query_short, 6 % at 2048; boundaries are now built once per call) and stripe strides at 4 KiB
   multiples aliasing in L1 (pitch is the stripe plus one cache line). long_uniform global linear
   18.5 to 28.6, uniform_4096 16.2 to 28.7, uniform_2048 27.4 to 28.9, skewed_lengths 21.8 to
   25.5. Two chains for affine were measured and rejected (uniform_2048 global affine 9.0 to 7.6);
   affine stays one chain. Striped affine on multi-block queries remains about 15 % under the
   single-stripe version (long_uniform 8.2 to 6.8) and is unexplained; the planner no longer
   sends affine to striped except sparse local batches.
4. **8-bit local pass.** Local interseq batches run first with `i8` scores (32 lanes, the same
   signed-floor model, ceiling 127 - match); lanes that saturate are redone through the existing
   SATURATED path. The byte body is 36 instructions and 6.0 cycles per 4 vectors of 32 lanes.
   Where scores fit, it pays twice: query_long local affine 16.4 to 32.3, query_short 13.4 to
   22.8. Where they do not it costs the probe: with the default schemes random 2048-mers score
   about 900 (linear 2/-1/-2) and 470 (affine -5/-1) locally, so every lane of a uniform batch
   saturates. Two measures recover that: the kernel abandons the byte pass once more than half
   the lanes have saturated (checked on the commit path, so a linear-phase batch wastes only
   the rows until the ceiling), and a per-query `ByteHint` drops bytes for later batches after
   one that saturated. uniform_2048 local linear: 22.4 at 16 bits, 18.9 with an unconditional
   probe, 21.8 with the abort; identity_99 local linear 16.0 to 24.8.
5. **Planner.** Interseq wins every dense cell now, global linear included; striped keeps sparse
   batches, where interseq pays for padding lanes, except affine outside local mode, where
   striped's lazy-F costs more than the padding (skewed global affine: interseq 12.5, striped
   6.1). `automatic` matches the best kernel in every measured cell.

GCUPS, one Zen 3 core, start of the pass / end:

| case | interseq | striped | scan | antidiagonal | automatic |
|---|---|---|---|---|---|
| uniform_2048 global linear | 26.2 / 30.9 | 27.4 / 28.9 | 10.7 / 10.7 | 15.2 / 15.0 | 31.0 |
| uniform_2048 global affine | 18.0 / 20.0 | 9.0 / 8.9 | 7.6 / 7.6 | 10.5 / 10.6 | 20.1 |
| uniform_2048 local linear | 19.6 / 21.8 | 16.9 / 17.1 | 9.3 / 9.3 | 11.6 / 11.8 | 21.8 |
| uniform_2048 local affine | 14.4 / 15.0 | 11.7 / 11.5 | 7.1 / 7.1 | 9.3 / 9.4 | 15.0 |
| uniform_4096 global linear | 22.7 / 33.2 | 16.2 / 28.7 | | | 33.1 |
| uniform_4096 global affine | 15.3 / 20.6 | 9.2 / 7.9 | | | 20.5 |
| long_uniform global linear | 11.5 / 16.8 | 18.5 / 28.6 | 10.8 / 10.7 | 14.0 / 14.0 | 28.7 |
| long_uniform global affine | 7.7 / 10.4 | 8.2 / 6.8 | 7.6 / 7.6 | 8.3 / 8.2 | 10.4 |
| long_uniform local linear | 10.8 / 10.8 | 14.9 / 21.7 | 10.1 / 10.1 | 12.2 / 12.2 | 21.7 |
| skewed_lengths global linear | 14.6 / 20.1 | 21.8 / 25.5 | 10.0 / 10.0 | 14.7 / 14.7 | 25.7 |
| skewed_lengths local affine | 8.8 / 9.0 | 11.3 / 10.7 | 6.9 / 7.0 | 8.7 / 8.8 | 10.8 |
| query_long local affine | 16.4 / 32.4 | 11.4 / 12.7 | | | 32.4 |
| query_short local affine | 13.4 / 22.7 | 6.4 / 6.0 | | | 22.7 |

Open items, in order of expected value: striped affine on multi-block queries (15 %); a two-row
pass for local mode (needs the first row in a second tile for the endpoint search); the two
unsigned compares emulated on AVX2 in lazy-F; and the byte pass for striped on short queries.

## Style pass and follow-up experiments (2026-11-02)

The style pass (kernel state by reference stated in STYLE.md, no `const_cast`, no lane-count
fields, the byte table and key lookup moved into the antidiagonal kernel, one `Stripes` layout
shared by striped and scan with blocks sized in bytes, named planner thresholds, the trace fill
in the kernels' H/E/F vocabulary) was gated and A/B-measured against the pre-pass build on one
core. Every production cell is within ±2 % and the sign flips between rounds; the striped
linear hot loop is instruction-identical before and after (59 instructions, llvm-mca 12
cycles). A first run read striped global linear 5 % lower, which traced to the loop's start
address (64-byte aligned before, +16 after, so the 318-byte loop spans one more line); a build
with `-falign-loops=64` did not change the picture either way and was not kept. Scan gained
from the two fixes striped already had (boundaries once per call, padded stride): uniform_2048
global linear 10.7 to 12.2.

Experiments, each gate-clean before measuring:

1. **BEST_BLOCK 16 / 32 / 64** (interseq local tracking blocks): query_long local affine 32.0 /
   33.3 / 33.4, query_short local affine 22.4 / 23.0 / 23.1, uniform_2048 local affine 15.0 /
   15.4 / 15.5, local linear flat at 32 and 2 % down at 64. Kept 32.
2. **STRIP_BYTES 16 / 20 / 24 / 32 KiB**: 24 KiB best or tied in all twelve interseq cells (16
   KiB costs 1 to 4 % on local). Unchanged.
3. **Interseq row pairs in local mode.** The first row's cells go to a second tile (`h_mid`)
   and each row keeps its own running maximum, so the rows commit in order and the tie rule
   holds. Single-chain local batches, which every i16 redo of a byte pass and every small batch
   is: long_uniform local linear 10.7 to 12.2 (12.8 in the final run), local affine 7.0 to 7.6
   (8.3); uniform_4096 local linear 20.5 to 23.1 (24.2), local affine 13.7 to 15.2 (16.3).
   Two-chain cells unchanged. Kept.
4. **Striped local rescan.** First attempt (record per lane the block of BEST_BLOCK segments
   that last raised its column maximum, search the lazy-F prefix, then that block, then
   everything as a fallback) measured 0 to 2 %, so the profile was taken by address: on
   uniform_2048 local linear 22 % of cycles sit in `stripe_offer`'s segment scan (compare,
   movemask, pext, tzcnt), 56 % in the DP body, 4 % in lazy-F. The fallback was the leak: on a
   tie whose first cell lies past the best's query end the block holds nothing in range and
   the fallback rescans the whole stripe for nothing. The first occurrence is provably in the
   lazy-F prefix or in the recorded block, so the fallback went; one-block stripes skip the
   tracker and the two searches merge when they overlap. uniform_2048 local linear 17.2 to
   18.7, query_long local linear 19.2 to 19.7, local affine +1 %; query_short local linear
   9.7 to 9.45 (per-column fixed cost on 7-segment stripes, not recovered); global cells
   unchanged. Kept.

GCUPS, one Zen 3 core, end of the 2026-10 pass / end of this one (cells that moved beyond
noise; the rest are unchanged):

| case | interseq | striped | scan |
|---|---|---|---|
| uniform_2048 global linear | 30.9 / 31.0 | 28.9 / 28.8 | 10.7 / 12.2 |
| uniform_2048 local linear | 21.8 / 22.2 | 17.1 / 18.7 | 9.3 / 10.0 |
| uniform_2048 local affine | 15.0 / 15.5 | 11.5 / 11.6 | 7.1 / 7.6 |
| uniform_4096 local linear | 20.5 / 24.2 | 19.8 / 19.8 | |
| uniform_4096 local affine | 13.7 / 16.3 | 11.0 / 11.0 | |
| long_uniform local linear | 10.7 / 12.8 | 21.7 / 21.2 | 10.1 / 11.3 |
| long_uniform local affine | 7.0 / 8.3 | 9.9 / 9.8 | 7.4 / 8.0 |
| query_long local affine | 32.4 / 32.5 | 12.6 / 12.6 | |
| query_short local affine | 22.7 / 22.9 | 6.0 / 5.9 | |

Open items after this pass: striped affine on multi-block queries (15 %); striped's per-column
fixed cost on short queries (query_short local linear striped at 9.5 against global 18.2, the DP
body is under 40 % of cycles there); the lazy-F unsigned compares on AVX2.

## Striped byte pass (2026-11-02, later the same day)

`kernel_striped<i8>` compiles from the same template (32 lanes, blocks of 4096 rows, `low`
indices and `stripe_prefix` penalties fit a byte), so `simd_score_bytes` now takes the kernel
and `score_batch` tries bytes for local striped batches as it did for interseq, with the same
`ByteHint`. The tests run `striped8` and `inter8` through `score_batch` (the planned path), the
other cases keep pinning a width. Gate: 0 failures.

What the byte pass meets on the kernel datasets, counted per batch with the 2/-1/-2 and
-5/-1 schemes: 92 % of all local targets saturate in bytes (interseq reports 96 % because its
abort marks the rest of a given-up batch). query_short and query_long (256 nt against 4096
nt) saturate 53 to 56 targets of 64 in linear mode, so the byte pass is dropped after every
query's first batch there, and with one batch per query it is tried every time. Striped had
no abort, so its first version ran the whole byte pass on saturated targets and redid them:
query_short local linear striped 9.7 to 4.9 in 0.5 s runs, 8.9 in 6 s runs. The kernel now
stops a target's columns once it passed the ceiling (two chains run while both are alive,
then each finishes alone); `saturated` is only ever set in local mode, so the other modes
keep their loop.

GCUPS, one Zen 3 core, striped rows, baseline / byte pass with abort (2 s runs, two rounds
alternating):

| case | linear | affine |
|---|---|---|
| query_long local | 19.6 / 18.8 | 12.5 / 23.9 |
| query_short local | 9.4 / 9.0 | 5.9 / 7.0 |
| identity_99 local | 21.1 / 21.0 | 3.4 / 3.6 |
| uniform_2048 local | 18.6 / 18.5 | 11.5 / 11.5 |
| long_uniform local | 21.0 / 21.1 | 9.6 / 9.8 |
| skewed_lengths local | 18.0 / 17.8 | 10.5 / 10.5 |
| query_short global | 18.2 / 18.3 | 7.4 / 7.5 |

Affine scores of a 256 nt query fit a byte, linear ones mostly do not: the linear cells pay the
columns until the ceiling (about 4 %), the affine cells gain up to 90 %. End to end through the
CLI (one thread, local, `--kernel striped`), the scheme decides: with 2/-1/-2 query_short runs
0.55 s before and 0.62 s after (0.99 s without the abort), uniform_2048 0.39 to 0.41; with
1/-3/-5, where random scores stay in the logarithmic phase, query_short runs 0.30 to 0.23 and
uniform_2048 0.18 to 0.11, below interseq's 0.19 with its own byte pass. The planner's
occupancy thresholds were swept on the 2/-1/-2 scheme, where interseq wins dense local
batches; under a low-scoring scheme striped with bytes wins uniform_2048 outright. The
crossover depends on the scheme (lazy-F and the rescan both cost less when the column maximum
rarely rises), which the planner does not know: open item.

Measurement note: the bench keeps one `ByteHint` per query for the duration of a repetition,
so a dataset with one batch per query pays the full first-iteration byte pass in every
repetition. With `--benchmark_min_time=0.5s` that first iteration is most of the run and
striped local rows read 10 to 50 % low; byte-pass rows need runs of 2 s or more, or the pinned
`i16` rows for the kernel alone.

Rejected: an eager first lazy-F pass for stripes of at most 8 segments (run the whole stripe
without the exit test, since the data-dependent exit mispredicts about once per column: on
query_short local linear striped 14 % of cycles sit in the lazy-F loop and 16 % on its exit
target). It gained 1 to 3 % on query_short local and lost 2 to 9 % on the affine cells of the
long datasets (identity_99 local affine 3.6 to 3.2): the byte pass makes 256 nt queries 8
segments, and where the gap is large the exit at segment 0 is predictable and the eager pass
is pure cost.

## Striped affine chains and block size (2026-11-05)

Rejected: two chains for affine striped, with and without a smaller block. The earlier reading
was that an affine pair leaves L1 (two chains of H, H', E and a profile stripe at 4 KiB each is
32 KiB); the smaller block was to make the pair fit. Four binaries A/B on one core, 2 s runs,
two rounds, GCUPS; base is one chain at 4 KiB:

| case | base | 2 chains, 4 KiB | 2 chains, 2 KiB | 1 chain, 2 KiB |
|---|---|---|---|---|
| long_uniform local affine (i16) | 9.85 | 9.7 | 9.1 | 8.4 |
| long_uniform global affine (i16) | 6.8 | 6.8 | 5.6 | 5.3 |
| uniform_2048 local affine | 11.5 | 11.5 | 10.2 | 9.4 |
| uniform_2048 global affine | 9.0 | 9.4 | 7.0 | 6.5 |
| query_long local affine | 24.0 | 24.0 | 21.1 | 19.8 |
| medium_uniform local affine (i16) | 9.7 | 10.4 | 10.4 | 9.6 |
| query_short global affine | 7.5 | 10.1 | 10.1 | 7.5 |
| skewed_lengths local affine | 10.4 | 10.5 | 9.6 | 8.9 |
| identity_99 local affine | 3.6 | 3.7 | 3.6 | 3.4 |

The pair at 4 KiB is not L1-bound: it matches the single chain on every long stripe and gains
only on short ones (medium_uniform 7 %, query_short global 35 %), where the planner sends
affine batches to interseq anyway. Under the low-scoring scheme, where the striped byte pass
runs to the end, the pair is again within 3 % except query_short local affine, 11 % slower.
The 2 KiB block costs 8 to 15 % by itself (the single-chain column): twice the block
boundaries and half the segments per column for the same lazy-F and offer cost. So the
affine stripe is bound by its own recurrence (the F to H to F chain at 3 cycles per segment
against 4.2 measured), not by the cache, and the block stays 4 KiB with one affine chain.

## Scheme-aware byte pass (2026-11-05)

The bench takes `--scoring=low`: the schemes 1/-3/-5 (linear) and 1/-3/-5/-2 (affine), under
which random pairs stay in the logarithmic phase and local scores fit a byte, so the byte pass
runs to the end instead of aborting at the ceiling. The validation gate passes under it for
every local dataset (the first gate of a surviving byte pass on long random data). Local
mode, one core, 2 s runs, GCUPS, default scheme / low scheme:

| case | interseq | striped |
|---|---|---|
| uniform_2048 linear (32 targets) | 22.5 / 25.0 | 18.7 / 46.3 |
| uniform_2048 affine | 16.1 / 16.4 | 10.2 / 26.5 |
| occupancy linear (16 targets) | 22.8 / 12.7 | 18.7 / 41.7 |
| long_uniform linear (8 targets) | 12.9 / 6.5 | 20.9 / 42.1 |
| skewed_lengths linear | 13.8 / 11.0 | 17.6 / 43.1 |
| query_short linear (256 nt queries) | 18.8 / 31.4 | 9.0 / 20.5 |
| query_short affine | 23.0 / 23.8 | 7.3 / 16.9 |
| query_long linear (256 nt targets) | 23.0 / 55.5 | 18.7 / 51.4 |
| query_long affine | 33.2 / 36.1 | 21.4 / 30.1 |
| identity_99 linear (saturates) | 25.4 / 25.3 | 21.2 / 22.7 |

Two things. Interseq's byte pass halves on the datasets with 16 or fewer targets per query
because its byte chains hold 32 targets: the batch that fills a 16-bit chain half fills a byte
chain, and the planner's occupancy was computed with 16-bit lanes, so the plan called those
batches dense. And the pinned interseq rows of every self-product dataset carry a hidden cost:
each query is among its own targets, so exactly one target per batch saturates in bytes and is
redone at 16 bits on the pinned kernel, which for interseq means one lane of sixteen in one
chain, about as long as the whole byte pass of a 32-target batch (measurement note below).

The length sweep with distinct query and target sets (64 random queries against 64 random
targets of the same length, so the byte batch is full and nothing saturates), low scheme,
GCUPS, interseq / striped, both in bytes:

| length | linear | affine |
|---|---|---|
| 256 | 32.4 / 18.4 | 24.1 / 16.5 |
| 512 | 43.0 / 29.9 | 29.9 / 23.2 |
| 768 | 45.2 / 37.5 | 31.0 / 26.3 |
| 1024 | 48.2 / 42.1 | 32.6 / 28.0 |
| 2048 | 53.7 / 51.0 | 35.0 / 30.6 |
| 4096 | 56.4 / 55.7 | 36.1 / 32.5 |

A full byte batch is interseq's at every length, by half on short queries and by a few
percent from 2048 up; the first reading of the self-product sweep, that striped's stripes won
full batches, was the redo cost. Interseq's byte body runs at 2.1 cycles per vector here,
near its llvm-mca count. Under the default scheme the same pairs score interseq 13 to 23
against striped 6 to 20 (bytes abort, then 16 bits), and at 512 and 768 in affine mode, where
random scores still fit a byte, striped's byte stripes run at half interseq's speed (6.7
against 12.8 at 512) because lazy-F costs more when the column maximum rises every column.

So an automatic batch resolves to two kernels when it is scored (`BatchKernels` from
`kernel_select`): `wide`, chosen as before for the planned width, and `bytes` for the local
byte pass, from the same occupancy computed at the byte width (chains of 32): interseq from
90 % of a byte batch, or from 70 % for queries of at most 512 rows (the crossovers above:
striped's share of a full interseq batch is 0.57 to 0.78 at 256 and 512 rows, 0.83 to 0.99
from 768 up); striped below. The planner cannot know the phase from the scheme, and it does
not need to: the byte kernel is the better kernel whenever the byte pass survives, and when it
does not both kernels abort at the ceiling.

The plan no longer resolves the kernel; `score_batch` and `score_batch_as` do, so the targets
redone at the next width are planned as the batch they are. The first version resolved in the
plan and the redo kept the batch's kernel, and the self-product datasets showed the cost:
uniform_2048 local linear automatic read 26 instead of striped's 46 under the low scheme, the
one self target redone on interseq. Resolved for the subset, the redo of one target is a
striped batch, and the same holds for a run whose byte pass finds a few true homologs among
unrelated targets, which is the case the byte pass exists for.

Automatic rows, one core, 2 s runs, before / after, default scheme and low scheme:

| case | default | low |
|---|---|---|
| uniform_2048 local linear | 22.4 / 22.6 | 25.1 / 43.4 |
| uniform_2048 local affine | 16.2 / 16.3 | 16.7 / 27.0 |
| uniform_4096 local linear | 24.1 / 24.2 | 13.0 / 47.5 |
| uniform_4096 local affine | 16.3 / 16.4 | 8.5 / 23.3 |
| occupancy local linear | 22.6 / 22.7 | 12.8 / 42.6 |
| occupancy local affine | 15.7 / 16.0 | 8.5 / 23.2 |
| long_uniform local linear | 20.9 / 20.8 | 42.4 / 41.3 |
| long_uniform local affine | 8.5 / 8.7 | 4.2 / 18.3 |
| skewed_lengths local linear | 17.7 / 17.7 | 43.3 / 43.4 |
| query_short local linear | 18.7 / 18.8 | 31.4 / 31.8 |
| query_long local affine | 32.7 / 33.2 | 36.1 / 36.0 |
| identity_99 local linear | 25.3 / 25.4 | 25.4 / 25.3 |

On the distinct-pair sweep the automatic rows equal the pinned interseq rows at every length
under both schemes (full byte batches). Gate: 0 failures under both schemes; unit tests pass.

Measurement note: on the self-product kernel datasets (uniform_*, long_uniform, occupancy,
skewed_lengths, medium_uniform) the pinned interseq rows pay the one-target redo and read low
under the low scheme (uniform_2048 local linear 25 against 43 to 54 on a full batch of
distinct pairs); the `automatic` rows do not. Measure interseq's byte pass on distinct sets
(`dataset/sweepq` on Richardson, 64 against 64 at one length).

## Distance to the limit (2026-11-10)

How far each kernel is from what the recurrence and the machine allow, established four ways
that do not depend on one another. Sources and tools are in `benchmarks/limits/`; everything
measured is one core of the EPYC 7513 at 3.656 GHz (frequency taken from an `imul` chain, not
assumed), `uniform_2048`, 16-bit lanes unless stated. One vector is 16 cells; GCUPS = 58.5 /
cycles per vector.

### 1. What the machine gives (`opthr.cpp`)

Twelve independent copies of one instruction per iteration, 256-bit operands:

| instruction | per cycle |
|---|---|
| `vpaddw`, `vpsubw`, `vpmaxuw`, `vpmaxsw`, `vpcmpgtw`, byte forms | 4.0 |
| `vpsubusw`, `vpaddusw`, `vpaddsw`, `vpsubusb` (saturating) | 2.0 |
| load, load-op (`vpaddw m256`), `vpmovsxbw m128` | 2.0 |
| store | 1.0 |

Dispatch is 6 macro-ops per cycle. The saturating forms run on two pipes only, half of what
llvm-mca's znver3 model assumes, and a 256-bit store costs a whole cycle of store capacity.

### 2. What the kernels do now

Counters (`perf stat -C`, three windows of six events so nothing is multiplexed), share of
samples inside the DP loop by address against the `asm.py` loop ranges, and the limit of the
loop's own instruction mix (the largest of instructions / 6, FP uops / 4, saturating / 2,
loads / 2, stores, and the carried chain's latency over the chains in flight):

| kernel, mode, gaps | GCUPS | cycles/vector | in DP loop | loop cycles/vector | mix limit | loop / limit |
|---|---|---|---|---|---|---|
| interseq global linear | 31.0 | 1.89 | 93 % | 1.75 | 1.50 | 86 % |
| interseq global affine | 19.6 | 2.97 | 94 % | 2.78 | 2.38 | 86 % |
| interseq local linear | 22.5 | 2.60 | 80 % | 2.08 | 1.75 | 84 % |
| interseq local affine | 16.3 | 3.59 | 84 % | 3.02 | 2.50 | 83 % |
| striped global linear | 28.7 | 2.04 | 81 % | 1.65 | 1.25 | 76 % |
| striped local linear | 18.6 | 3.15 | 64 % | 2.02 | 1.54 | 76 % |
| striped local affine | 11.4 | 5.11 | 71 % | 3.63 | 3.00 | 83 % |
| interseq local linear, bytes | 53.5 | 2.18 | 85 % | 1.76 | 1.50 | 85 % |

(The byte row is `pair_2048` under the low scheme, 32 cells per vector.) The compiled loops run
at 76 to 86 % of the limit of the instructions they contain, with IPC 4.0 to 5.2 on a 6-wide
core, and for interseq three limits coincide (instruction count, FP uops and the carried
chain all give 1.5 for global linear), so that figure is what a loop at its bound looks like.
Nothing in the loops is waste: no vector stack traffic (one scalar stride reload per four
vectors in interseq affine), register-file stalls 4 to 15 % of cycles, branch misses under
one per hundred vectors in interseq. The bare loop of the same formulation in `floor.cpp`
measures 1.85 to 2.04 cycles per vector for interseq global linear against the kernel's 1.89:
the non-local interseq kernel is its inner loop.

Outside the loop: 7 % in non-local interseq, 16 to 20 % in local interseq (the per-row commit
9 %, block compares and row setup 7 %, profile build 3 %), 19 % in striped global linear, 24 to
36 % in local striped (lazy-F, the offer scan, column setup).

### 3. What the recurrence needs (`cellmin.cpp`, `proofs.py`, `equivalence.py`)

`cellmin` enumerates every straight-line program of a given length over add, sub, the unsigned
saturating add and sub and the signed and unsigned max and min, and tests each on cell inputs
harvested from real DP matrices, so the absence of a program is a proof for this instruction
set:

| cell | fewest operations | the kernels use |
|---|---|---|
| linear gaps, as stored now (H) | 4 (none with 3 among 1.3 M programs) | 5 |
| linear gaps, local (floor at zero) | 4 (none with 3) | 5, plus the running maximum |
| linear gaps, shifted (Y, below) | 3 (none with 2) | |
| affine gaps, as stored now | 8 (none with 7 among 91 G programs, eight shards) | 8 |
| affine gaps, shifted, nine encodings of E and F | 6 (none with 5) | |

The shifted form adds the potential x(i + j) to every cell, x the extension penalty:
Y = H + x(i + j). A gap step then costs nothing, a diagonal step gains 2x (folded into the
profile), and what is left of the gap arithmetic is one subtraction of c = open - extend per
cell:

    Y(i,j)  = max(Y(i-1,j-1) + s + 2x, Ey(i,j), Fy(i,j))
    Ey(i,j) = max(Y(i,j-1) - c, Ey(i,j-1))        linear gaps: Ey = Y(i,j-1), no arithmetic
    Fy(i,j) = max(Y(i-1,j) - c, Fy(i-1,j))

`proofs.py` proves the inductive step with Z3 over unbounded integers for every position and
every scheme with open <= extend <= 0; `equivalence.py` checks every cell and every mode's
score for all pairs of sequences up to length 5 over two letters, 36 schemes and the four
non-local modes (553 536 alignments, 9.6 M cells), and that Y, Ey and Fy never fall below
-3c - x, so a constant bias keeps them unsigned. The span is match * shorter + x * (rows +
columns) + 3c, the same order as the present one, so the 16-bit range is unchanged. It does
not apply to local mode: the floor would move with the antidiagonal and the running maximum
would need the shift taken out per cell, which costs more than it saves.

Two identities are proved for 16-bit vectors as well: the carried gap need not pass through H,
max(subus(max(t, f), o), subus(f, x)) = max(subus(t, o), subus(f, min(o, x))), which takes the
affine chain from three operations to two in the present encoding; and one saturating
subtract serves both neighbours of a linear cell, max(subus(l, g), subus(u, g)) =
subus(max(l, u), g).

### 4. What each formulation costs on this core (`floor.cpp`)

The bare recurrences in the kernels' shapes (same strips, profile stream, chains), nothing
around them; ranges over three builds, cycles per vector:

| shape | as now | two rows per pass | shifted | shifted, two rows |
|---|---|---|---|---|
| interseq linear, 2 chains | 1.85 to 2.04 | 1.58 to 1.64 | 1.56 to 1.67 | 1.20 to 1.27 |
| interseq affine, 2 chains | 2.85 to 3.24 | 2.58 to 2.65 | 2.59 to 2.69 | 2.12 to 2.31 |
| interseq linear, 1 chain (row pair) | | 1.74 | | 1.32 |
| striped linear, 2 chains | 1.77 to 1.83 | | 1.39 to 1.54 | |
| striped affine, 1 chain | 3.38 | | 2.54 to 2.59 | |

and within the present encoding: the short affine chain 2.85 to 2.90 (striped, from 3.38);
one subtract per linear cell 1.81 to 1.87 (from 1.85 to 2.04) and 2.06 in local form (from
2.18); plain instead of saturating subtracts 1.86 to 1.94, no gain; the carried gap joined
last so its chain is two operations instead of three 1.93, no gain; strips of 48 to 288
columns within 4 % of each other.

### 5. Where that leaves each kernel

Absolute floor = the proved operation count plus the profile fetch, at 4 FP uops per cycle,
with two rows per pass so the stores are not the limit:

| cell | floor, cycles (GCUPS) | best formulation measured bare | kernel now | kernel / floor |
|---|---|---|---|---|
| non-local linear | 1.00 (58) | 1.20 to 1.27 (46 to 49) | 1.89 (31.0) | 53 % |
| non-local affine | 1.75 (33) | 2.12 to 2.31 (25 to 28) | 2.97 (19.6) | 59 % |
| local linear | 1.50 (39) | 2.06 (28) | 2.60 (22.5) | 58 % |
| local affine | 2.50 (23) | present form | 3.59 (16.3) | 70 % |

So the earlier conclusion, that the kernels are at their limit, holds for the loops as
written (section 2) and not for the formulation. What the measurements say is left, largest
first:

1. **Non-local modes, shifted recurrence with two rows per pass.** Interseq global linear
   31 to about 44 (bare 46 to 49, less the 7 % outside the loop), global affine 19.6 to about
   25; striped global linear's loop 15 to 22 % shorter. Costs: the profile holds s + 2x (must
   fit a byte), boundaries and the bottom and right offers carry the shift, the width test
   changes formula. Local mode keeps the present form.
2. **Two rows per pass for two chains, present encoding.** The row pair exists for one chain;
   with two chains it halves the stores and a quarter of the loads: 1.89 to about 1.6 (31 to
   about 35), affine 2.97 to about 2.6. Non-local modes; local needs the first row stored
   and was not measured.
3. **Short carried chain in striped affine**, any mode, present encoding: the main loop 15 %
   shorter (it is 52 to 71 % of striped affine time).
4. **Local mode outside the loop**: 16 to 36 % of cycles are the commit, the offer scan and
   lazy-F. The loop itself has 5 % (one subtract).

Checked and found not to cost anything: strip width against L1 (the real kernel is flat from
48 to 384 columns in bytes and words, though byte mode misses L1 on 0.45 loads per vector:
the streams are prefetched); the two-pipe saturating subtracts; the association of the carried
gap; stack traffic.
