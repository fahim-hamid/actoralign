# Benchmarks

`PLAN.md` says what is measured and why. This file says how to run it.

## On Richardson

From a clean checkout of the commit to measure (Linux x86-64, Docker):

```sh
benchmarks/run.sh build      # image actoralign-bench:<commit>
benchmarks/run.sh paper      # validation gate, then the experiments; follows the log
benchmarks/run.sh fetch      # tables, figures and raw rows into ./benchmark-results/
```

`paper` runs detached inside one long-lived container, so the terminal can close;
`run.sh status` says where it is and `run.sh paper` again resumes: what is already measured
is skipped. Arguments go through to `benchmark.py paper`:

```sh
benchmarks/run.sh paper --plan       # list the pending jobs with cells and estimated time
benchmarks/run.sh paper 1 5 tools    # chosen experiments, by id or name
benchmarks/run.sh paper --quick      # minutes: first 8 records, one repetition; not a measurement
benchmarks/run.sh paper 3 --force    # measure again
```

`run.sh stop` stops a run and keeps its rows; `run.sh shell` opens a shell in the container;
`run.sh down` removes the container. Results live in the Docker volume `actoralign-results`
until `fetch` copies them out. The script refuses to start while another benchmark container is
measuring. Richardson's physical cores are CPUs 0-63 (`BENCH_CPUS`). A tree with uncommitted
changes needs `build --dirty` and writes to `<commit>-dirty/`.

Richardson is shared, and other users' jobs wander between cores. The runner deals with that
in three ways. Before every kernel case it picks a physical core on which neither hardware
thread is busy, and records it in the `cpu` column. Every row carries `other_load`, the number
of CPUs on the whole machine that were busy with something else just before the job. And the
header prints a warning naming the busy CPUs. A single-core row is clean on an idle core; a
64-thread row is clean only when `other_load` is zero, so check that column, and for the
scaling and tools experiments ask for the machine or run when it is quiet.

## Anywhere

Configure with `-DACTORALIGN_BUILD_BENCHMARKS=ON` and build `actoralign`, `actoralign-bench`
and `actoralign-executors` into `build-bench/`. WFA2 is fetched everywhere, ksw2, SSW and Opal
on x86-64, parasail is used when it is installed.

```sh
python3 benchmarks/benchmark.py paper --quick    # every experiment end to end on tiny inputs
python3 benchmarks/benchmark.py tables --quick   # tables/ again from raw/
python3 benchmarks/plots.py --quick              # figures/ (needs matplotlib)
```

Cases that need a library, program or CPU count this machine lacks become table rows with
`status = unavailable` and the reason.

## Results

```
benchmark-results/<commit>/
  metadata.json   commit, compiler, tool versions, kernel, governor, CPUs
  raw/            kernels.csv, runs.csv, failures.csv, gate.log
  tables/         e01_grid.csv ... e09_tools.csv: one row per case of the experiment
  figures/        e01_grid.pdf ...: drawn from tables/ only
  inputs/         the datasets as the binaries read them (links, or the first N records)
```

A table row is one case: its fields, `status` (`ok`, `pending`, `failed`, `unsupported`,
`unavailable`) with a `reason`, `n`, the median, minimum and maximum GCUPS, and the columns of
its experiment (speedup, efficiency, wall and CPU seconds, peak RSS, saturated share). Raw rows are appended the moment a repetition or trial finishes and are never rewritten.

## Experiments as data

`benchmark.toml` holds the datasets and the nine experiments. An experiment is a list of parts;
a part names a harness and the values of its fields, and the runner takes their cross product.
To add a case, add a value; nothing is encoded in C++ or in a filter.

Kernel cases are named `dataset/mode/gaps/kernel/width/batchN[/trace]`: `kernel` is one of ours,
`automatic`, or a library with width `lib`; width `auto` is the production path, `i8` the local
byte pass alone, `i16` and `i32` a forced width; `batchN` limits the targets per batch (0
automatic); `/trace` adds traceback for every pair. Executor cases are
`dataset/mode/gaps/direct|pool/tN/batchN`.

## Low-level commands

```sh
build-bench/actoralign-bench --list=1                                  # field values and libraries
build-bench/actoralign-bench --case=pair_2048/local/affine/interseq/auto/batch0
build-bench/actoralign-bench --validate=1 --case=... --case=...        # the gate on these cases
python3 benchmarks/benchmark.py kernels 'pair_2048/local,global/affine/interseq,striped/auto/batch0'
python3 benchmarks/benchmark.py executors 'many_256/local/affine/pool/t8,t64/batch0'
```

A field of a case may list alternatives with commas. `--dataset=DIR` points the bench binaries
at a directory of `<name>_query.fasta` and `<name>_target.fasta`; the default is
`dataset/kernels`. `--scoring=low` on `actoralign-bench` switches to the low-scoring schemes
(1, -3, -5 and 1, -3, -5, -2), under which local scores of long random pairs fit a byte; no
paper experiment uses it.

Regenerate the synthetic inputs with `python3 dataset/kernels/generate.py` (`--check` verifies).
