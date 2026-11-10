# Paper benchmark plan

Claim to support: ActorAlign is the fastest exhaustive pairwise DNA aligner on a CPU, across
local, global and semi-global modes with linear and affine gaps, because (1) its SIMD kernels are
the fastest per core, (2) its actor runtime scales them to a whole machine with almost no loss,
and (3) the complete program, including traceback and output, keeps most of that throughput.
A companion paper covers the kernels at instruction level (Group E).

Every number comes from one of three harnesses, all driven by `benchmark.py`:

| Harness | Boundary | Measures |
| --- | --- | --- |
| `actoralign-bench` (Google Benchmark) | K: kernel, in-process, one pinned core, through `batch_plan_make` + `score_batch` | our kernels, widths, occupancy, traceback, competitor libraries |
| `actoralign-executors` (Google Benchmark) | X: in-process, the production batch plan run by a direct loop or a `std::thread` pool | the executor baseline that the CAF runtime is compared against |
| fresh `actoralign` process via `benchmark.py run` | S: score only (`--score-threshold INT_MAX`, output to `/dev/null`). A: traceback plus a real output format | scaling, pipeline cost, memory, competitor tools |

## Measurement rules

| Rule | Value |
| --- | --- |
| Machine | Richardson, 2x EPYC 7513, 2 sockets x 32 cores, AVX2, Zen 3. SMT siblings are never used: 64 threads maximum, one per physical core. Topology is re-detected per run. |
| Build | One pinned commit, `clang++-23 -O3 -march=native -stdlib=libc++`, built in the Docker image. |
| Scoring | Linear: match 2, mismatch -1, gap -2. Affine: 2, -1, open -5, extend -1 (a length-k gap scores -5-(k-1)). Match means the IUPAC masks intersect; N matches nothing. Every competitor receives the same 15x15 matrix. |
| Work unit | Useful cells U = sum over scheduled pairs of query length x target length. GCUPS = U / wall / 1e9. 1 TCUPS = 1000 GCUPS on one wall-clock interval. Padding, saturation redo and traceback never add to U. |
| Trials | Process runs: one warm-up, five timed fresh processes per configuration, median with min and max. Kernel suite: Google Benchmark repetitions 5, median. |
| Process metrics | Wall time, user+system CPU seconds and peak RSS from `wait4` rusage. CPU utilisation = CPU seconds / wall. CPU efficiency = U / CPU seconds. |
| Counters | Host `perf stat -p` attached to the bench process inside the container (perf_event_paranoid is -1; host and image share glibc 2.39). Cycles, instructions, L1d and L2 misses, branch misses, Zen 3 store-forwarding and misaligned-load events. |
| Validation gate | `actoralign-bench --validate` compares every kernel, width and competitor library against a reference kernel of another layout at 32 bits (interseq for striped, striped for everything else) on every dataset, mode and gap model before anything is timed. Unsupported cells are N/A with a reason, never zero. |
| Outputs | Raw CSV appended per trial: `kernels.csv` (K and X), `runs.csv` (S and A), `counters.csv`, `loops.csv`. `summary.csv` holds median, min, max, speedup and efficiency per configuration. `plots.py` reads only these files and writes one PDF plus one CSV with exactly the plotted numbers per figure. |

## Inputs

`dataset/kernels/generate.py` writes every synthetic set with fixed seeds. The human gene sets
are used as they are. Process runs use deterministic subsets: the first Q records as queries and
the first T as targets, printed with the exact cell count.

| Set | Content | Used by |
| --- | --- | --- |
| `tiny_many`, `short_many`, `medium_uniform`, `uniform_2048`, `uniform_4096`, `long_uniform` | Uniform 128, 256, 1024, 2048, 4096, 8192 nt self-products, 65536 bases each side | A1, A2, E |
| `query_short`, `query_long` | 256 nt against 4096 nt and the transpose | A2 |
| `skewed_lengths` | Log-uniform 128 to 8192 nt | A2 packing, kernel selection |
| `occupancy` | 16 x 16 of 2048 nt; batch limits 1, 2, 4, 8, 16 | A4 |
| `identity_50`, `identity_80`, `identity_95`, `identity_99` | One 8192 nt query against 32 mutated copies with substitutions and indels; every pair is homologous | A3 redo rate, C5 traceback, D1 validation |
| `reads_short` | 4000 reads of 150 nt sampled from `human_genes_500_5000` with 1 % error, query-fixed | B1, C1 |
| `reads_long` | 400 reads of 5 to 20 knt with 5 % error, overlap | C1 |
| `human-500-5000` | 800 genes, median 2.6 knt, 4.3e12 cells | B, C, D2 |
| `human-500-70000` | 800 genes, median 10 knt | B4 weak scaling |
| `human-10000-30000` | 800 genes, median 17 knt, 2.1e14 cells | B1, B5, D2 |
| `human-50000-70000` | 800 genes, median 59 knt; 100 x 800 subset = 2.8e14 cells | B5 headline, C3 |

## Group A: SIMD-level acceleration (boundary K)

| Experiment | Cases | Figure or table |
| --- | --- | --- |
| A1 kernel grid | striped, scan, antidiagonal, interseq x 5 modes x 2 gap models on `uniform_2048` | Heat map of GCUPS; speedup over scan |
| A2 shape | Same kernels on the six uniform sets, both query sets and `skewed_lengths` | GCUPS versus length per kernel with `automatic` overlaid |
| A3 width | `i16` versus `i32` cases on `medium_uniform` and `long_uniform`; redo rate on `identity_99` | Table |
| A4 occupancy | interseq on `occupancy` with batch limit 1 to 16 | GCUPS versus lanes filled |
| A5 counters | `perf stat` for A1: cycles per cell, IPC, L1d misses per cell | Table |

## Group B: thread-level acceleration (boundary S)

| Experiment | Cases | Figure or table |
| --- | --- | --- |
| B1 strong scaling | 1, 2, 4, 8, 16, 32, 64 cores on `human-500-5000`, `human-10000-30000`, `reads_short`; local and global, linear and affine | GCUPS versus cores; speedup and parallel efficiency |
| B2 per-core retention | Aggregate GCUPS / 64 against the A1 single-core number of the same kernel | One number per mode |
| B3 sockets | 32 cores packed on one socket versus 16+16; 64 cores packed versus NUMA-interleaved, set with `--cpuset` | Small table |
| B4 weak scaling | Query count grows with cores on `human-500-70000` | Line |
| B5 headline | 64 cores on the `human-50000-70000` subset and full `human-10000-30000` | Machine TCUPS at S and A |

## Group C: whole-program cost (boundaries X, S, A)

| Experiment | Cases | Figure or table |
| --- | --- | --- |
| C1 pipeline stack | `human-500-5000` at 64 cores: score only; PAF; SAM; BAM; BLAST XML; EMBOSS | Stacked wall and CPU seconds |
| C2 CAF overhead | `short_many` and `medium_uniform` through `actoralign-executors` (direct, pool at 1 to 64 threads) and through `actoralign`, batch limit 1, 4, 16, 64 and automatic | GCUPS versus batch limit per executor; the pool-to-CAF gap is the actor cost |
| C3 memory | Peak RSS versus threads 1 to 64 on `human-500-5000`, and versus length across the uniform sets at 64 threads | Two lines |
| C4 efficiency | CPU utilisation and cells per CPU second for B1 and C1 | Table |
| C5 traceback share | `identity` sets with and without traceback, local and global, in the kernel suite (`trace` cases) | Table |

## Group D: comparison with other tools

| Tier | Tools | Boundary | Cases |
| --- | --- | --- | --- |
| D1 libraries | parasail (striped, scan), SSW, ksw2 `extz2_sse`, Opal, WFA2-lib | K: same pairs, same pinned core, registered as extra kernels in `actoralign-bench` | A1 grid wherever the library supports the mode and gap model |
| D2 programs | sw-actors (local linear; the direct predecessor), parasail_aligner, SWIPE, SeqAn3 adapter, BLAST (heuristic, labelled) | S and A at 1, 32 and 64 threads | `human-500-5000` and `human-10000-30000`, local linear and affine |

Library conventions, all checked by the gate on Richardson (2026-10-08): parasail charges open
on the first gap symbol (open 5, extend 1; linear 2, 2) and takes the 15x15 matrix; its
semi-global names are `sg` (overlap), `sg_dx` (query-fixed) and `sg_qx` (target-fixed), the
`sg_qb_qe`/`sg_db_de` family does not exist in 2.6.2, and the `diag` functions return invalid
scores with this matrix, so they are not used. Farrar's lazy-F early exit in parasail's
non-trace striped functions and in SSW is inexact when open equals extend (912 against 915 from
parasail's own reference on one pair of `uniform_2048`), so both run affine gaps only. Opal uses
the parasail convention with arbitrary alphabets and passed every mode. ksw2 charges q + k*e
(q 4, e 1; linear q 0, e 2), global only, score only, and reads mat[0]/mat[1] as match/mismatch,
so it gets the 2-bit alphabet with N fifth. WFA2 minimises cost with match 0: for global
alignment score = (n+m) - 3*mismatches - 3*gap symbols (linear) or - (4 + 2k) per gap (affine),
so its result converts exactly.

## Group E: kernel internals (companion paper)

All on the measured AVX2 binary of the pinned commit. `asm.py` extracts every out-of-line kernel
instantiation (`kernel_<name><Score, Local, Linear>` in the `N_AVX2` namespace), finds the hot
inner loop by picking the innermost backward branch with the most vector instructions, writes the
loop to `loops/<kernel>_<width>_<local>_<gaps>.s`, runs `llvm-mca -mcpu=znver3` and writes
`loops.csv`.

| Experiment | Artefact | Columns in `loops.csv` or table |
| --- | --- | --- |
| E1 inner loops | Annotated listing per kernel x width x local x gaps; two shown in the paper (interseq linear, striped affine lazy-F), the rest in an appendix | instructions, bytes, loads, stores, shuffles, saturating ops, max ops, compares, spills |
| E2 throughput model | llvm-mca summary and bottleneck analysis | uops, block RThroughput, IPC, critical resource, port pressure FP0-3 |
| E3 dependency chains | mca timeline critical path on the H and F recurrence versus interseq's independent lanes | chain cycles per column; predicted versus measured cycles per cell |
| E4 lane crossing | Count of `vperm2i128`, `vpalignr`, `vinserti128`, `vextracti128`, `vpshufb` per cell; same code built for SSE4 versus AVX2 (`HWY_COMPILE_ONLY` targets) | shuffles per cell; 128 to 256-bit speedup per kernel |
| E5 lazy-F statistics | Correction passes per column from a diagnostic counter build; `branch-misses` per cell | histogram linear versus affine, random versus homologous |
| E6 memory behaviour | Loads and stores per cell from the listing; working set per query length; `perf stat` L1d/L2 misses, `ls_bad_status2.stli_other`, `ls_misal_loads.ma64` before (`/old` tree) and after the alignment fixes | table |
| E7 register pressure | ymm registers live in the loop; spill moves to `rsp`-relative memory | count per loop |
| E8 peak and roofline | Zen 3 four 256-bit pipes and uops.info throughputs for `vpaddsw`, `vpmaxsw`; peak cells per cycle = lanes / (vector ops per cell / sustained ops per cycle); effective GHz = cycles / task-clock | achieved fraction per kernel |
| E9 score model | Plain i16 values in every mode: gap penalties as unsigned saturating subtraction give the local zero floor for free, a per-row ceiling check routes lanes that approach 32767 to an i32 redo; redo rate on real data; i32 cost against the lane ratio 2.0 | table |
| E10 Highway codegen | Highway op to AVX2 instruction and count; places where Highway emits more than hand intrinsics would | table |
| E11 dispatch and code size | bytes per target, loop body bytes against 32 KB L1i | one line |

Tools: `llvm-objdump`, `llvm-mca` (znver3), `perf stat` and `perf annotate` on the host,
`perf record -e ibs_op` for instruction-level stall attribution, uops.info tables.

## Runner interface

`benchmark.py run` is the one long-running command. It must never look stuck.

- Header: host, CPU model, allowed CPUs, git commit and dirty flag, binary paths, tool versions.
- One line per configuration before it starts: index of total, key, exact command.
- While a child runs, a status line redrawn every second on a TTY and printed every 30 s
  otherwise: trial n of 5, elapsed, child CPU seconds, resident set, estimate of the remaining time
  from the cell count and the throughput of the previous trial or the nearest finished
  configuration, and an overall ETA.
- `status.json` in the results directory is rewritten on every tick: current key, trial, elapsed,
  done and total counts, ETA. `benchmark.py status` prints it, which works through `docker exec`.
- Stall detection: if the child's CPU time has not advanced for 60 s the status line says
  `stalled`; after a hard limit of max(10 min, 20x the estimate) the child is killed and the trial
  recorded as failed with the reason.
- Every trial row is appended to `runs.csv` the moment it finishes. A rerun skips keys that have
  five successful trials; `--force` repeats them.
- The end prints a table of medians per configuration, failures and skipped cases, and the paths
  of every file written.

## Harness files

| File | Role |
| --- | --- |
| `benchmarks/bench.h` | dataset loading, name tables, scoring presets shared by the two Google Benchmark binaries |
| `benchmarks/kernels.cpp` | `actoralign-bench`: kernel grid, `i16`/`i32` width cases, `occupancy` batch limits, `trace` cases, `--validate` |
| `benchmarks/libs.cpp` | competitor library kernels compiled into `actoralign-bench` when the library is available |
| `benchmarks/executors.cpp` | `actoralign-executors`: direct loop and `std::thread` pool over the production plan |
| `benchmarks/benchmark.py` | `kernels`, `executors`, `run`, `counters`, `status`, `summary` |
| `benchmarks/asm.py` | loop extraction and llvm-mca, `loops.csv` |
| `benchmarks/limits/` | standalone limit study: `opthr.cpp`, `floor.cpp`, `cellmin.cpp`, `proofs.py`, `equivalence.py` (not built by CMake; compile lines in each file) |
| `benchmarks/plots.py` | figures and per-figure CSV from the CSV files |
| `benchmarks/benchmark.toml` | datasets and the experiment table |
| `benchmarks/Dockerfile` | toolchain, competitor tools and libraries, llvm tools, matplotlib |

No change in `src`.

## Figures

1. Kernel heat map and speedup over scan (A1).
2. GCUPS versus length per kernel with `automatic` overlaid (A2).
3. Interseq occupancy and i16 versus i32 (A3, A4).
4. Strong scaling GCUPS and efficiency, one socket and two (B1, B3).
5. Executor comparison and batch limit sweep (C2).
6. Pipeline stack by format and traceback share by identity (C1, C5).
7. Peak RSS versus threads and length (C3).
8. Tool comparison, library tier and program tier (D1, D2).

Tables: machine and build header, validation results, counters per kernel (A5, E6), loop
statistics (E1, E2, E7), headline TCUPS (B5), CPU efficiency (C4).

## Order

1. Generate inputs, build both bench binaries, run the validation gate for every kernel and
   library. Nothing is timed before this passes.
2. Group A and E on Richardson: kernel suite pinned to one core, counters from the host, `asm.py`.
3. Group B and C with `benchmark.py run` in a container pinned to 64 physical cores. One night.
4. Group D2 with the same runner.
5. `plots.py` and the tables.
