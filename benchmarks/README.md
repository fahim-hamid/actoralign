# Benchmarks

`PLAN.md` says what is measured and why. This file says how to run it. Everything is driven by
`benchmark.py` (Python standard library only; `plots.py` needs matplotlib) and writes CSV files
under `benchmark-results/`.

| Command | Boundary | Writes |
| --- | --- | --- |
| `benchmark.py kernels` | in-process kernels and competitor libraries, one pinned core | `kernels.csv` |
| `benchmark.py executors` | in-process direct loop and thread pool over the production plan | `kernels.csv` (suite `executors`) |
| `benchmark.py run` | fresh `actoralign` and competitor processes | `runs.csv`, `status.json` |
| `benchmark.py counters` | host `perf stat` attached to a kernel case | `counters.csv` |
| `benchmark.py summary` | medians, spread, speedup, efficiency | `summary.csv`, `kernels_summary.csv` |
| `asm.py` | inner-loop listings and llvm-mca models | `loops/loops.csv`, `loops/*.s`, `loops/*.mca` |
| `limits/` | distance to the limit: measured instruction throughput (`opthr.cpp`), bare recurrences (`floor.cpp`), fewest operations per cell (`cellmin.cpp`), Z3 proofs and a bounded check of the reformulations (`proofs.py`, `equivalence.py`) | stdout; see KERNEL-ANALYSIS.md |
| `plots.py` | figures and one CSV per figure | `figures/` |

## Build

Linux x86-64 with Docker. The image holds the compiler, the competitor tools and libraries, and
both ActorAlign binaries.

```sh
docker build -f benchmarks/Dockerfile -t actoralign-bench .
```

Without Docker, configure with `-DACTORALIGN_BUILD_BENCHMARKS=ON` and build `actoralign`,
`actoralign-bench` and `actoralign-executors`. ksw2, SSW, Opal and WFA2-lib are fetched at
configure time; parasail is used when `parasail.h` and `libparasail` are installed. The script
looks for binaries in `build-bench/` and `build/`, or in `ACTORALIGN_BINARY`, `ACTORALIGN_BENCH`
and `ACTORALIGN_EXECUTORS`.

Regenerate the synthetic inputs with `python3 dataset/kernels/generate.py` (`--check` verifies).

## Validation gate

Every kernel, width and competitor library is compared against a reference kernel of another
layout at 32 bits (interseq checks striped, striped checks everything else) before timing:

```sh
build-bench/actoralign-bench --validate=all          # every case, slow
build-bench/actoralign-bench --validate='^uniform_2048/'
python3 benchmarks/benchmark.py kernels --validate '^uniform_2048/' --filter '^uniform_2048/'
```

ActorAlign kernels must match score and endpoints; libraries must match the score. A failure
exits nonzero and prints the first mismatching pairs.

## Kernel suites

```sh
python3 benchmarks/benchmark.py kernels --cpu 8 --filter '^uniform_2048/(local|global)/'
python3 benchmarks/benchmark.py executors --filter '^short_many/local/linear/'
build-bench/actoralign-bench --list=1                # every kernel case name
```

Kernel case names are `dataset/mode/gaps/kernel/width/batchN[/trace]`: width `auto` is the
production path, `i16` and `i32` force a score width, `lib` marks a competitor library, `batchN`
is the batch limit (0 automatic) and `/trace` adds traceback for every pair. Executor case names
are `dataset/mode/gaps/{direct|pool}/tN/batchN`. The filter is a regular expression over the
name. Each repetition becomes one row of `kernels.csv`; GCUPS is DP cells per second.

## Process runs

`benchmark.toml` holds the datasets and the experiment table. Run everything, or named
experiments:

```sh
python3 benchmarks/benchmark.py run --plan                    # list without running
python3 benchmarks/benchmark.py run scaling formats
python3 benchmarks/benchmark.py run tools --only human-500-5000 --repeat 3
```

Each configuration runs one warm-up and `repeat` timed trials (default 5) as fresh processes.
Every trial is appended to `runs.csv` with wall time, CPU time, peak RSS and GCUPS. A rerun
skips configurations that already have enough successful trials; `--force` repeats them.

The runner prints one line per configuration with the exact command, then a status line (TTY)
or a heartbeat every 30 s (logs) with elapsed time, child CPU seconds, resident set, the
estimated run time and the estimated time remaining. A child whose CPU time stops advancing for
60 s is marked `STALLED`; after max(10 min, 20x estimate) it is killed and recorded as failed.
`status.json` is rewritten every second:

```sh
docker exec actoralign-bench-run python3 benchmarks/benchmark.py status
```

## Counters and loops

`counters` needs host `perf` and attaches to the bench process, which may run in a container:

```sh
python3 benchmarks/benchmark.py counters --container aa-bench --cpu 8 --filter '^uniform_2048/local/linear/.*/auto/batch0$'
python3 benchmarks/asm.py --binary build-bench/actoralign-bench           # N_AVX2 loops, znver3 model
```

## Summary and figures

```sh
python3 benchmarks/benchmark.py summary
python3 benchmarks/plots.py
```

`summary.csv` has one row per configuration with median, min and max wall time, GCUPS, CPU
seconds, peak RSS, speedup over the one-thread row and parallel efficiency. `plots.py` writes
`figures/figN_*.pdf` and the matching `.csv` with exactly the plotted numbers.

## Docker on Richardson

```sh
docker create --name actoralign-bench-run --cpuset-cpus 0-63 -e PYTHONUNBUFFERED=1 actoralign-bench run
docker start actoralign-bench-run
docker logs --tail 50 --follow actoralign-bench-run
docker exec actoralign-bench-run python3 benchmarks/benchmark.py status
mkdir -p benchmark-results && docker cp actoralign-bench-run:/opt/actoralign/benchmark-results/. benchmark-results/
```

Richardson's physical cores are CPUs 0-63 (SMT siblings 64-127 are never used). Run the kernel
suite in its own container pinned to one core, never two benchmark containers at once. Stop with
`docker stop --timeout 30`, resume with `docker start`; do not use `--rm` or `docker pause`.
