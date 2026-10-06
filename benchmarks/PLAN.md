# Paper benchmark replacement

Status: proposed replacement, grounded in the current source; no new performance
results claimed. The old runner remains until the replacement passes preflight.
Docker is the default dependency bundle: the compiler, libraries, comparison tools
and reporting tools are installed in the image, not on the benchmark host. Project
files, datasets and exported results stay under the user's home on Richardson.
Use an already accessible Docker runtime; rootless Docker is an option where its
host prerequisites are satisfied. No sudo or host configuration changes are part
of the benchmark workflow.

## Questions and measurement boundaries

Give local, global and semiglobal equal prominence, each with linear and affine
gaps. Within semiglobal, report overlap, query-fixed and target-fixed separately.
Do not pool their timings into an unexplained average.

Use three boundaries throughout:

1. **Kernel:** preloaded sequences, one pinned thread, direct production scoring
   API, including its normal packing/profile construction and scratch allocation.
   An explicitly labelled profile-reuse experiment may amortize setup separately.
2. **Parallel scoring:** preloaded sequences and a prepared batch plan; one wall
   clock from releasing work until all scoring results have been consumed.
   Include scheduling and result reduction. Report startup separately.
3. **Application:** fresh process, input through output, including startup,
   validation, batch construction, scoring, traceback, formatting and writes.

For the exact scheduled pair set P, useful cells U = sum(|q| * |t| for (q,t) in P).
For a full Cartesian product this is sum(query lengths) * sum(target lengths).
GCUPS = U / elapsed_seconds / 1e9. **1 TCUPS means 1,000 GCUPS across the machine
at boundary 2**, using a single elapsed interval, never summed worker times.
Report boundary 1 and boundary 3 throughput alongside it with explicit labels.
Padding and correction passes do not increase U. Traceback work is separate.

## Experiment set

| Experiment | Controlled comparison | Main measurements |
| --- | --- | --- |
| A1: kernels | Scalar, intersequence, antidiagonal, striped, scan; one physical core; identical logical pairs and common target blocks | Useful GCUPS, time/pair, cycles/cell, instructions/cell, actual width/ISA, setup share |
| A2: SIMD | Same algorithm and score width at available Highway scalar/128/256-bit targets; i16 versus i32 on identical safe inputs | Speedup, occupancy, frequency, instruction and dependency changes |
| A3: production policy | Automatic versus forced kernels using their natural production batch plans | Scoring makespan, actual kernel/width distribution, batch count and occupancy |
| B: threads | Fixed pair set at 1, 2, 4, 8, 16, 32, 64 physical cores; 128 logical CPUs as a separate SMT point, subject to available allocation | GCUPS, speedup, parallel efficiency, CPU-seconds, load imbalance |
| C: external tools | ActorAlign, Parasail, SeqAn3, sw-actors on validated equivalent cases | Score/endpoints and traceback tracks; elapsed, CPU-seconds and peak RSS |
| D1: execution overhead | Direct loop, simple worker pool and production CAF execution of the same batch plan and work body | Scoring makespan, CPU-seconds, batch latency, scheduler samples |
| D2: memory | Vary sequence length, pair count, workers and in-flight query window independently | Peak RSS, arena peak use, buffer high-water marks, throughput |
| D3: pipeline and I/O | Score/endpoints; then traceback; then formatting to a discard sink; then real file output | Stage CPU cost, total elapsed, bytes, write cost, peak RSS |

A1 is an algorithm comparison. The existing i64 scalar reference versus i16 SIMD
is not a pure measurement of SIMD speedup; use A2 for that claim. Record unsupported
ISA/width configurations explicitly. Do not infer actual dispatch from CPU flags.
Richardson's previously observed configuration is two EPYC 7513 sockets, 64 physical
cores and 128 hardware threads, with AVX2; re-detect topology and affinity per run.

Do not execute every diagnostic against every dataset. Use all alignment modes
and both gap models in the main kernel, scaling and supported external comparisons.
Use representative short, medium and long cases for the other diagnostics, with
matched local/global/semiglobal panels. Keep full tables available alongside figures.

## Workloads

Use one IUPAC implementation. ACGT-only input is an ambiguity-density case, not a
second alphabet mode. Generate reproducible query/target files once, with fixed
seeds, and reuse them across tools and thread counts. Print paths, seeds and input
statistics in the log.

- Shape baseline: 128x128, 512x512, 2048x2048, 8192x8192, 256x8192 and its transpose.
- Packing: uniform lengths versus mixed lengths with the same useful cell budget;
  include a bimodal or recorded real length distribution. Use the actual planner.
- Sequence content: unrelated sequences, controlled homologues at 50/80/95/99%
  identity, long indels and low complexity. These expose correction-pass and
  traceback behavior that length alone misses. Record the generator's identity
  definition and measured statistics after indels and ambiguity insertion.
- Ambiguity sensitivity: 0/1/10/25%, with N and intersecting ambiguity codes tested
  separately. This is a small sweep, not another full benchmark matrix.
- Width: paired i16/i32 tests on safe inputs; separate cases genuinely requiring
  i32. Preflight bounds and record actual widening. Never label automatic widening
  as an i16 result.
- Intersequence: full production batches are the baseline. Derive batch sizes from
  SIMD lane count; test underfilled batches and length tails only as diagnostics.
- Output: explicitly include high-hit and low-hit workloads. Fix selection rules
  and report pairs scored, alignments traced, records emitted and bytes written.

Retain the four human datasets as real workloads. Current inventory:

| FASTA basename | Sequences | Length min / median / max | Full self-Cartesian cells |
| --- | ---: | --- | ---: |
| human_genes_500_5000 | 800 | 504 / 2,558 / 4,991 | 4.325e12 |
| human_genes_500_70000 | 800 | 517 / 10,412 / 69,100 | 1.730e14 |
| human_genes_10000_30000 | 800 | 10,002 / 17,271 / 29,992 | 2.133e14 |
| human_genes_50000_70000 | 800 | 50,002 / 58,869 / 69,988 | 2.229e15 |

The first three contain no ambiguity; the last has approximately 0.000214%
ambiguous bases. They cannot alone establish ambiguity behavior. The largest full
self-comparison takes about 37 minutes even at 1 TCUPS. Use deterministic, disjoint
query and target subsets for routine sweeps, retaining length distributions and
enough batches to occupy every worker. Print the deterministic subset rule/seed
and exact pair counts; do not create a separate dataset registry.
Reserve a full-scale run for the machine throughput result. State whether identity
pairs and symmetric duplicate pairs are present; keep the rule identical across tools.

Strong scaling keeps the pair set fixed. A small weak-scaling supplement increases
independent pairs proportionally to cores, not both query and target counts by that
factor. Avoid merely replaying a tiny cache-hot block as the real-data workload.
Use a pilot to select fixed workloads large enough for stable timing; freeze them
before measurements and do not change work per competitor to obtain similar times.

## External comparison contract

Pin source revisions and compiler settings. Parasail, SeqAn3 and sw-actors are
required comparisons, but every result must first pass a capability/correctness
gate. Publish unsupported cells as N/A with reasons, not as empty successful work.

- Score matrix: match +2, mismatch -1, using ActorAlign's exact mask intersection.
  U normalizes to T. N has mask zero and mismatches everything, including N.
  Export the same 15x15 matrix to adapters; selecting a dna15 alphabet is insufficient.
- Linear gap: -2 per symbol. Affine: -5 opening, -1 extension, with a length-k gap
  scoring -5 - (k-1). Include one- and two-symbol gap tests to catch conventions.
- SeqAn3 uses open + k*extension: configure affine open=-4, extension=-1; linear
  open=0, extension=-2. See its [gap-cost documentation](https://docs.seqan.de/seqan3/main_user/classseqan3_1_1align__cfg_1_1gap__cost__affine.html).
- Parasail takes positive penalties, opening charged on the first gap symbol;
  affine open=5/extend=1, linear open=2/extend=2. Its APIs distinguish score,
  traceback, SIMD algorithms and widths, and expose saturation. Select appropriate
  variants rather than fixing every comparison to trace-scan-i32. See the
  [official API description](https://github.com/jeffdaily/parasail).
- Global consumes both sequences. Query-fixed semiglobal consumes the query with
  target overhangs free; target-fixed is the converse. Overlap permits free terminal
  overhangs on either sequence. Record all four free-end flags and validate against
  boundary fixtures; do not assume the word “semiglobal” means the same configuration.
- Score/endpoints and full alignment are distinct tracks. Validate equal optimal
  scores; different tied endpoints/CIGARs are acceptable if they satisfy the same
  boundary conditions and rescore correctly. Require exact tie agreement only if
  the experiment explicitly standardizes tie-breaking.
- Disable filtering for exhaustive result comparisons. A threshold of zero would
  discard legitimate negative global scores. Keep a separate production filtering
  experiment with equivalent semantics and counts.

Audit the pinned [sw-actors source](https://git.cs.usask.ca/numerical_simulations_lab/actors/papers/sw-actors)
for actual modes, gap models, ambiguity semantics and output capabilities before
promising coverage. Its old invocation only establishes a local linear use case.
Do not add new alignment algorithms to a competitor and report them as its original
implementation. An ACGT-only shared subset is valid if clearly labelled.

For Parasail and SeqAn, use thin native adapters without O(Q*T) pair materialization
or a shared atomic increment per result. Separate controlled library comparisons
under a common executor from each tool's native parallel/application behavior.
Select best supported configurations on calibration cases, then freeze selection
for held-out measurements. Also retain width-controlled comparisons. Include profile
construction or explicitly report its amortization. Do not compare PAF generation
against SAM generation against a private binary dump as equivalent output work.

## Instrumentation changes

Keep the production structure: Input -> Parse & Validate -> Batch -> DP -> Traceback
-> Output. Add measurement at these boundaries, not callbacks inside the DP cells.

| Location | Small change |
| --- | --- |
| src/cli.cpp | Explicit alignment mode, actual score/endpoints-only execution, and explicit filtering policy. Remove the benchmark's extreme-threshold workaround. |
| src/instrument.h / .cpp | Readable timing/counter summaries, run/score wall intervals, per-role aggregates, dispatch and batch counters; distinguish elapsed scope sums from CPU time. |
| src/align/batch.cpp and kernel dispatch | Kernel/width/ISA counts, useful work and padding occupancy, batch size/length histograms. Optional diagnostic correction-pass counters compiled out of headline builds. |
| src/runtime/runtime.cpp | Real score-only completion boundary; requested/actual workers; queue/in-flight high-water marks; optional sampled queue and handler timings. Share the batch work body with the benchmark executor. |
| src/os/os.h / .cpp | Arena peak used bytes and accessible capacity, reported separately from virtual reservation and process RSS. |
| Output path | Separate traceback, encode and write scopes; record emitted records and bytes. |

Existing inclusive/self scopes measure elapsed time within each thread. Summing them
does not produce the machine's critical path or exact CAF overhead. Report useful
cells / total duration for aggregate rates, never the mean of per-batch GCUPS.
Optional coarse thread CPU clocks and sampled traces explain attribution; benchmark
their overhead and retain uninstrumented headline runs. Do not stack overlapping
worker wall times into a “100% of elapsed” chart.

Use external process wall time, user+system CPU time and peak RSS independently of
internal instrumentation. Linux [getrusage](https://man7.org/linux/man-pages/man2/getrusage.2.html)
reports peak RSS in KiB; use the direct child's usage and a fresh process per trial.
Virtual arena reservation is not RAM; writable arena pages need not be resident.
Track input storage, plan size, scratch and queued CIGAR/output buffers separately.
Do not sum individual phase peaks and call that process peak memory.

CPU utilization = process CPU seconds / elapsed seconds, expressed as average busy
logical CPUs. CPU efficiency = useful cells / CPU seconds. Strong-scaling speedup
S(p)=T(1)/T(p), efficiency=S(p)/p for allocated physical cores. Report SMT separately.

For actor cost, run identical score-only work through direct, pool and CAF execution.
Keep batch plan, arenas, output consumption and CPU budget comparable. The CAF/pool
delta is the total executor effect, including scheduling and locality. A no-op or
checksum payload with identical job counts diagnoses dispatch cost; do not subtract
its timing and claim an exact isolated CAF cost. Supplement with sampled profiles.

For I/O, separate logical bytes from storage bytes; Linux
[/proc/PID/io](https://man7.org/linux/man-pages/man5/proc_pid_io.5.html) distinguishes them.
Use warm-cache runs as the reproducible default, and label first-read/cache state
honestly. No privileged cache dropping. Formatting to /dev/null still costs CPU.
Label buffered file completion separately from an explicitly fsynced durability run.

## Richardson protocol and instruction analysis

Discover allowed CPUs, sockets, NUMA nodes and SMT siblings. Pin single-core runs;
pack 1..32 cores onto one socket, then use both sockets, with SMT a separate point
when that topology/allocation is available. Keep helpers within the same total
cpuset budget across tools; requested worker count is not total OS thread count.
Record first-touch/input placement and memory policy. A separate packed-versus-spread
NUMA diagnostic can explain cross-socket scaling; do not change placement silently.

Use perf stat on representative scoring cases: task-clock, cycles, instructions,
branches/misses, supported cache events and context switches/migrations. Gate the
region when supported; otherwise label whole-process counters or use a long scoring
region and quantify setup. Record event enabled/running time and avoid heavily
multiplexed groups. Per-model events come from the actual machine's perf list.
Unavailable counters are missing with a reason, not zero. See
[perf stat](https://man7.org/linux/man-pages/man1/perf-stat.1.html).

Disassemble the exact measured binary and analyze representative inner loops with
LLVM-MCA's Zen3 target: instruction mix, dependency chains, loads/stores, spills,
shuffles and predicted throughput. Count loop overhead and correction passes too.
Predictions explain measured changes; they do not establish application throughput.
Distinguish retired instructions/macro-ops from execution micro-ops. Preserve these
small diagnostics under the result run, not a new benchmarks/analysis directory.

One warmup outside the timed region; five independent process trials per headline
configuration, in randomized blocks with the seed and actual order in stdout. Report median, spread
and paired speedups; increase repetitions only where observed variability warrants
it, with a stated rule. Print a short run header with source revision and dirty
status, compiler/build settings, tool versions, CPU topology and available affinity.
Print relevant resource constraints and load observations alongside the results.

## Small one-off utility

Replace the old runner/config/adapter workflow and simplify the retained Docker
packaging around the same runner:

```text
benchmarks/
  README.md       exact Docker build/run commands and interpretation
  Dockerfile      pinned compiler, dependencies, competitors and benchmark tools
  bench.py        case tables, generation, validation, runs, stdout and CSV summaries
  bench.cpp       direct kernel driver and direct/pool/CAF controls
  compare.cpp     thin Parasail/SeqAn adapters; sw-actors invoked by bench.py
  CMakeLists.txt  ordinary targets using explicit dependency prefixes
```

Keep cases in a short, readable table at the top of bench.py, with ordinary CLI
options for suite, dataset, threads, repeats, seed and output directory. One invocation
validates, runs the selected cases, prints the summary and writes CSV results.
No configuration-file system,
manifest, JSON output, schema versioning, automatic resume or result database.
Paper plotting can be a later small script consuming the CSV files directly.

Build the image once and run bench.py inside it. Pin dependencies in the Dockerfile
and print their versions in the run header. Bundle plotting dependencies too, so
later paper figures need no host Python setup. Allow the runner and input datasets
to be read-only bind mounts, with any generated data/output in a writable directory
under the user's home. Changing Python case tables or CLI options must not require
rebuilding the image; C++ changes do require rebuilding the relevant targets.
Preserve user ownership of exported files. No downloads during timed runs.

Use explicit x86-64/Zen3 build settings for Richardson instead of deriving
`-march=native` from an unrelated image builder. Execute paper measurements on
Richardson's native Linux CPU, not through architecture emulation. Start the
container before measurements; the runner inside it measures fresh benchmark child
processes, excluding Docker startup. Record image identity, effective affinity,
CPU quota/throttling and memory limits; use the same resource settings for every
tool. The same runner and CLI options support native diagnostic runs when needed.

Preflight Docker access and hardware-counter access separately. Docker packaging
does not grant host perf permissions, and its default seccomp policy restricts
`perf_event_open`; record unavailable diagnostics explicitly. Use supported,
permitted profiling access or a native diagnostic run, without making privileged
containers a requirement. See Docker's [seccomp documentation](https://docs.docker.com/engine/security/seccomp/)
and [rootless prerequisites](https://docs.docker.com/engine/security/rootless/).

Use straightforward functions and switches; no plugin registry, benchmark service,
database or general-purpose experiment framework. Enumerate pairs in bounded chunks.
Validation uses pair-indexed results; timed consumption uses per-worker reductions
merged once. Print expected/completed pair counts and correctness status. Checksums
may help detect missing work internally but do not replace scalar correctness checks.

Stdout is the live progress and debugging interface:

- A short header identifies the machine, build, scoring rules, input and seed.
- Before each trial, flush a progress line with case, tool/kernel, mode, gap model,
  width, threads and repeat number, followed by the exact child command.
- Stream child diagnostics as they arrive. Merge child stderr into the runner's
  stdout so one saved log captures errors; do not buffer output until process exit.
- After each trial, print elapsed time, scoring GCUPS, CPU seconds, peak RSS and
  completed work. Print available phase/perf details with units and clear labels.
- End with a readable table of medians and spread, plus failures and unsupported
  cases. Keep a consistent column layout so results are easy to copy into a paper.
- A mismatch prints case/seed, pair IDs, expected/actual scores and relevant
  settings. A crash or timeout prints the command, exit status and elapsed time.
  Stop on unexpected failure by default and return a nonzero exit status. Known
  unsupported combinations print SKIP with the reason before timed execution.

Print start/end progress outside measured regions; no logging per cell or batch in
headline runs. An optional verbose mode can expose detailed diagnostics, clearly
labelled as a diagnostic run. Preserve logs with ordinary shell redirection or tee;
document pipefail when piping so benchmark failures remain visible to the shell.
No per-trial artifact directories or automatic log-management machinery are needed.

Write a small final set of CSV files into the selected output directory:

| File | Contents |
| --- | --- |
| trials.csv | One row per trial: case, dataset/subset/seed, tool, kernel, mode/free ends, scoring, requested/actual width and workers, ISA, measurement boundary, repeat, useful cells, completed pairs, wall/scoring seconds, GCUPS, CPU seconds, peak RSS bytes, status and failure reason. |
| summary.csv | One row per comparable configuration: successful/failed/skipped counts, median and spread of throughput/time/CPU/RSS, and scaling speedup/efficiency where a matching baseline exists. |
| stages.csv | Per-trial phase measurements: stage, worker role, elapsed scope sum, CPU time when collected, calls and work/byte counts. Distinguish summed worker durations from wall intervals. |
| perf.csv | Per-trial hardware counters: event, value, unit, enabled/running time and availability reason. |

Use Python's standard csv module, ordinary headers and numeric values without
display suffixes; put units in column names or the unit column. Share a simple
trial number across files. Keep configuration fields in trials/summary so plots
need no separate metadata file. Unsupported or failed trials remain visible;
unavailable measurements are empty fields with a reason, not zero. Aggregate only
valid comparable trials, keeping measurement boundaries and configurations separate.

Append and flush trial/stage/perf rows after each trial, outside its measured region,
so completed data survives interruption. Write summary.csv at completion and on
handled failures/interrupts using completed trials; print all file paths at the end.
An empty diagnostic CSV can contain just its header. This is a few CSV writers,
not a separate export framework. Use a fresh output directory per run.

Missing measurements and unsupported counters print N/A with a reason, never zero.
Invalid scoring results receive no valid throughput. Saturation reruns, if allowed
by the production policy, include all attempts in elapsed time and print the final
width. Never silently skip failed cases.

Two run sizes suffice: smoke (correctness and execution checks) and paper (the fixed
experiment set). The CSVs should contain the measurements for six paper figures:
kernel/shape, SIMD/width, strong scaling, external comparison, memory, and
pipeline/executor cost. Figure generation is separate from the benchmark loop.

## Implementation order and acceptance

1. Freeze scoring/boundary contracts and add adapter correctness fixtures, including
   ambiguity, N, ties, negative global scores, long gaps and width limits. Audit
   sw-actors capabilities. Validate small cases against scalar and sampled larger
   cases against independent implementations; verify CIGAR scores and boundaries.
2. Add CLI modes, real score-only execution and the minimal metrics above. Check
   existing tests and instrumented-versus-uninstrumented overhead.
3. Implement the compact direct driver, equivalent external adapters and executor
   controls; consume all requested results and prove identical scheduled work.
4. Replace the old Python workflow with the small runner, stdout summaries and CSV
   exports; update the Docker image to bundle all required dependencies. Smoke every supported
   mode/gap/backend combination inside the image; fail visibly otherwise.
5. Run a short Richardson container pilot with home-directory inputs/results to
   check Docker access, CPU placement, permissions, counters, memory and stable
   run lengths. Fix the paper case table and defaults afterwards.
6. Run the paper suite, saving stdout and the final CSVs with timings and validation results.
   State separately whether the 1 TCUPS parallel-scoring target was reached.
