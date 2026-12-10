# Paper benchmark plan

Claim to support: ActorAlign is the fastest exhaustive pairwise DNA aligner on a CPU, across
local, global and semi-global modes with linear and affine gaps, because (1) its SIMD kernels are
the fastest per core, (2) its actor runtime scales them to a whole machine with almost no loss,
and (3) the complete program, including traceback and output, keeps most of that throughput.

Nine experiments carry it. `benchmark.toml` lists them as data, `benchmark.py paper` runs them,
and each writes one CSV under `tables/` that holds exactly the numbers of its table or figure.
`README.md` says how to run them.

## Harnesses

| Harness | Boundary | Measures |
| --- | --- | --- |
| `kernels`: `actoralign-bench` (Google Benchmark) | in process, one pinned core, through `batch_plan_make` and `score_batch` | our kernels, forced widths, batch limits, traceback, competitor libraries |
| `executors`: `actoralign-executors` (Google Benchmark) | in process, the production batch plan run by a direct loop or a `std::thread` pool | what the same batches give without actors, input or output |
| `process`: a fresh `actoralign` or competitor process | score only (`--score-threshold INT_MAX`, output to `/dev/null`), or traceback plus a real output format | scaling, runtime overhead, whole-program cost, other programs |

## Measurement rules

| Rule | Value |
| --- | --- |
| Machine | Richardson, 2x EPYC 7513, 2 sockets x 32 cores, AVX2, Zen 3. SMT siblings are never used: 64 threads maximum, one per physical core. Topology is read per run. |
| Build | One pinned commit, `clang++-23 -O3 -march=znver3 -stdlib=libc++`, built in the Docker image; every competitor is built there with the same compiler and `-march`. |
| Scoring | Linear: match 2, mismatch -1, gap -2. Affine: 2, -1, open -5, extend -1 (a length-k gap scores -5-(k-1)). Match means the IUPAC masks intersect; N matches nothing. Every competitor receives the same 15x15 matrix. |
| Work unit | Useful cells U = sum over scheduled pairs of query length x target length. GCUPS = U / wall / 1e9. 1 TCUPS = 1000 GCUPS. Padding, saturation redo and traceback never add to U. |
| Trials | Process runs: one warm-up, then five timed fresh processes (three where `benchmark.toml` says so, for configurations whose trials take minutes); median with min and max. Kernel and executor cases: five repetitions of at least 0.5 s, median with min and max. The tables carry `n`. |
| Process metrics | Wall time from the instant `wait4` returns, user+system CPU seconds and peak RSS from its rusage. CPU utilisation = CPU seconds / wall. |
| Shared machine | A kernel case runs on a physical core whose two hardware threads are idle, chosen before the case and recorded. Every row records `other_load`, the busy CPUs of the whole machine just before the job; a multi-threaded row counts only when it is zero. |
| Validation gate | Before a kernel case is timed, `actoralign-bench --validate=1` compares it against a reference kernel of another layout at 32 bits (interseq checks striped, striped checks everything else and the libraries): score and end cell for our kernels, score for libraries. A byte-pass case is compared on the targets it did not saturate. A mismatch stops the run. |
| Not applicable | A case a library or program cannot run is a table row with `status = unsupported` and the reason, never a zero. One that this machine cannot run is `unavailable`. |
| Results | `benchmark-results/<commit>/`: `metadata.json` (commit, compiler, tool versions, kernel, governor, CPUs), `raw/` (every repetition and trial, appended as it finishes), `tables/`, `figures/`. Another commit writes to another directory. |

## Inputs

`dataset/kernels/generate.py` writes every synthetic set with fixed seeds; `--check` verifies the
committed files. Queries and targets are always distinct files: a set aligned against itself
puts one identical pair in every batch, and that pair alone decides the width of the batch.

| Set | Content | Used by |
| --- | --- | --- |
| `pair_128` to `pair_8192` | random queries against 64 random targets of the same length; 64 queries up to 2048 nt, then 16 and 4, at most 1.7e10 cells | 1, 2, 3 |
| `mixed` | 64 x 64 with log-uniform lengths 128 to 8192 nt | 2 |
| `identity_50`, `_80`, `_95`, `_99` | one 8192 nt query against 32 mutated copies with substitutions and indels | 3, 4 |
| `many_256`, `many_1024` | 4096 x 4096 of 256 nt and 1024 x 1024 of 1024 nt, 1.1e12 cells each, so that a 64-thread process run lasts about a second | 6 |
| `reads-short` | 4000 reads of 150 nt sampled from `human_genes_500_5000` with 1 % error | 5 |
| `human-500-5000` | 800 genes, median 2.6 knt | 5, 7, 8, 9 |
| `human-10000-30000` | 800 genes, median 17 knt | 5, 9 |
| `human-50000-70000` | 800 genes, median 59 knt; the first 50 as queries | 8 |

Process runs take the first Q records as queries (`-qQ` in the dataset name, `tT` for targets)
where the full set would make a trial last longer than a few minutes; GCUPS is per cell, so
rows on different subsets of a set compare. Experiment 6 runs 64 threads on the whole `many_*`
sets and 1 and 8 threads on their first queries.

## Experiments

| # | Name | Harness | What it shows | Output |
| --- | --- | --- | --- | --- |
| 1 | `grid` | kernels | Every kernel, the automatic choice and every library on 2048 nt pairs, five modes, two gap models: who is fastest per core, and where a library has no entry. | heat map, `e01_grid.csv` |
| 2 | `length` | kernels | The same from 128 to 8192 nt and on mixed lengths, local and global: the automatic choice follows the best kernel, and the lead over the best library holds at every length. | figure, `e02_length.csv` |
| 3 | `width` | kernels | Forced 8, 16 and 32-bit lanes against the automatic path, with the share of targets the byte pass saturates; and interseq with the batch limited to 1 to 32 targets: what a lane and an empty lane cost. | figure, `e03_width.csv` |
| 4 | `identity` | kernels | 50 to 99 % identity, with and without traceback, against parasail and WFA2: where the wavefront method wins, and what traceback adds. | figure, `e04_identity.csv` |
| 5 | `scaling` | process, executors | 1 to 64 threads on two human sets and on reads, score only, with the thread pool as the ideal line: speedup and efficiency of the runtime. | figure, `e05_scaling.csv` |
| 6 | `overhead` | executors, process | Direct loop, thread pool and the actor runtime on many short pairs, batch limit 1 to 64 and automatic, at 1, 8 and 64 threads; a one-query run gives start-up and parsing: the cost of an actor message per batch. | figure, `e06_overhead.csv` |
| 7 | `sockets` | process | 16 and 32 workers packed on one socket against split over two. | `e07_sockets.csv` |
| 8 | `program` | process | 64 threads, score only against PAF, SAM and BAM output, with CPU seconds and peak memory; the 59 knt set gives the headline TCUPS. | `e08_program.csv` |
| 9 | `tools` | process | Local alignment with traceback in sw-actors (the direct predecessor, linear gaps only), parasail_aligner, SWIPE and a SeqAn3 adapter, at 1 and 64 threads. | figure, `e09_tools.csv` |

Seven figures (1, 2, 3, 4, 5, 6, 9) and three tables (7, 8, and the machine and build header
from `metadata.json`).

Not in the set, on purpose: weak scaling (the pairs are independent, so it repeats strong
scaling), BLAST (a heuristic answers another question), BLAST XML and EMBOSS output timings,
and a second architecture.

## Library conventions

All checked by the gate. parasail charges open on the first gap symbol (open 5, extend 1; linear
2, 2) and takes the 15x15 matrix; its semi-global names are `sg` (overlap), `sg_dx`
(query-fixed) and `sg_qx` (target-fixed), and its `diag` functions return invalid scores with
this matrix, so they are not used. Farrar's lazy-F early exit in parasail's non-trace striped
functions and in SSW is inexact when open equals extend, so both run affine gaps only. Opal uses
the parasail convention with arbitrary alphabets. ksw2 charges q + k*e (q 4, e 1; linear q 0,
e 2), global only, score only, and reads mat[0]/mat[1] as match/mismatch, so it gets the 2-bit
alphabet with N fifth. WFA2 minimises cost with match 0: for global alignment score = (n+m) -
3*mismatches - 3*gap symbols (linear) or - (4 + 2k) per gap (affine), so its result converts
exactly.

## Files

| File | Role |
| --- | --- |
| `benchmark.toml` | datasets and the nine experiments |
| `benchmark.py` | `paper`, `tables`, `status`, and the low-level `kernels`, `executors` |
| `plots.py` | figures from `tables/` |
| `run.sh` | host side on Richardson: image, container, copying results out |
| `Dockerfile` | toolchain, competitor programs and libraries, the tree of one commit |
| `bench.h`, `kernels.cpp`, `libs.cpp` | `actoralign-bench`: cases by name, forced widths, `--validate` |
| `executors.cpp` | `actoralign-executors`: direct loop and thread pool over the production plan |
| `seqan.cpp`, `CMakeLists.txt` | the SeqAn3 adapter program |

## Order

1. `run.sh build` on the pinned commit.
2. `run.sh paper`: the gate, then experiments 1 to 9. One night.
3. `run.sh fetch`: tables, figures and raw rows copied out.
