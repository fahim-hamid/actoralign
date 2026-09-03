# Benchmarks

Use these instructions on a Linux x86-64 host.
The user must have access to the Docker daemon.

## Get the source

Use these commands for a new checkout:

```sh
cd ~
git clone --branch main https://github.com/fahim-hamid/actoralign.git
cd actoralign
```

Use these commands to update an existing checkout:

```sh
cd ~/actoralign
git status --short
git pull --ff-only origin main
```

Resolve local changes before you pull.
Do not update the source during a benchmark run.

## Configure the runs

Edit `benchmarks/benchmark.toml` before you build the image.
A host-file change has no effect until you build the image again.

Each `[[main]]` table defines one ActorAlign workload.
ActorAlign aligns each FASTA file against itself.

```toml
[[main]]
name = "human-500-5000"
fasta = "dataset/human/human_genes_500_5000.fasta"
batch_size = 0
threads = [1, 2, 4, 8, 16, 32, "max"]
```

Use these fields in each `[[main]]` table:

| Field | Required value |
| --- | --- |
| `name` | A unique workload name. |
| `fasta` | A FASTA path relative to the repository root. |
| `batch_size` | `0` for automatic batching, or a positive maximum batch size. |
| `threads` | A nonempty list of positive integers or `"max"`. |

`"max"` uses all CPUs that are available to the container.
The runner skips a thread count that is larger than the available CPU count.

The `[alts]` table defines the alternative-tool workloads.

```toml
[alts]
inputs = ["human-500-5000", "human-10000-30000"]
threads = [1, "max"]
tools = ["actoralign", "sw-actors", "parasail", "seqan", "swipe", "blast"]
```

Use these fields in the `[alts]` table:

| Field | Required value |
| --- | --- |
| `inputs` | A list of names from the `[[main]]` tables. |
| `threads` | A nonempty list of positive integers or `"max"`. |
| `tools` | A list of supported tool names. |

The supported tool names are `actoralign`, `sw-actors`, `parasail`, `seqan`, `swipe`, and `blast`.
The kernel suite uses the fixed data and settings in `benchmark.py`.
The TOML file does not configure the kernel suite.

## Build the image

Run this command from the repository root:

```sh
docker build -f benchmarks/Dockerfile -t actoralign-bench .
```

Run this command to inspect the complete plan:

```sh
docker run --rm actoralign-bench plan all
```

Replace `all` with `main`, `kernel`, or `alts` to inspect one suite.

## Start the benchmarks

Create a named container:

```sh
docker create \
  --name actoralign-bench-run \
  -e PYTHONUNBUFFERED=1 \
  actoralign-bench run all
```

Start the container in the background:

```sh
docker start actoralign-bench-run
```

The container continues to run after the SSH connection closes.
Do not use `--rm` for a benchmark container.
The container stores all completed results.

Replace `run all` in the create command with one of these commands:

```text
run main
run kernel
run alts
```

Use a different container name for each concurrent run.
Do not run concurrent benchmarks on the same host for paper measurements.

## Check the progress

Show the container state:

```sh
docker ps -a --filter name=actoralign-bench-run
```

Show the last 50 log lines:

```sh
docker logs --tail 50 actoralign-bench-run
```

Follow new log lines:

```sh
docker logs --tail 50 --follow actoralign-bench-run
```

Use `Ctrl-C` to stop the log view.
This action does not stop the benchmark.
Other users in the Docker group can use the same log commands.

Show the exit state:

```sh
docker inspect --format '{{.State.Status}} {{.State.ExitCode}}' actoralign-bench-run
```

An exit code of `0` shows a successful run.

## Stop and resume the benchmarks

Use this command for a safe pause:

```sh
docker stop --timeout 30 actoralign-bench-run
```

The stop command interrupts the active case.
The completed cases remain in the container.

Use this command to resume the run:

```sh
docker start actoralign-bench-run
```

The runner skips each completed case.
The runner repeats the interrupted case.

Do not use `docker pause` during a benchmark.
A paused interval can increase the measured wall time.

## Run selected cases

Use `--only` with a case-label substring:

```sh
docker create \
  --name actoralign-kernel-run \
  -e PYTHONUNBUFFERED=1 \
  actoralign-bench run kernel --only medium_uniform/interseq
docker start actoralign-kernel-run
```

The match is not case-sensitive.
Multiple `--only` options select the union of all matches.

Use `--force` to repeat and replace completed matching cases:

```sh
docker create \
  --name actoralign-forced-run \
  -e PYTHONUNBUFFERED=1 \
  actoralign-bench run kernel --only medium_uniform/interseq --force
docker start actoralign-forced-run
```

## Copy the results

The runner writes a result after each completed case.
The runner writes the CSV files after the selected suite completes.

Copy all results to the checkout:

```sh
mkdir -p benchmark-results
docker cp actoralign-bench-run:/opt/actoralign/benchmark-results/. benchmark-results/
```

Use `docker cp` on Richardson.
Do not bind mount a Richardson home directory into the container.
The Richardson Docker daemon cannot access that filesystem through a bind mount.

The result directory contains these files:

| Path | Contents |
| --- | --- |
| `benchmark-results/metadata.json` | Machine, compiler, tool, source, and configuration data. |
| `benchmark-results/**/result.json` | The result for one completed case. |
| `benchmark-results/**/stdout.log` | Standard output from one case. |
| `benchmark-results/**/stderr.log` | Standard error from one case. |
| `benchmark-results/csv/all.csv` | All completed results. |
| `benchmark-results/csv/<dataset>.csv` | Completed results for one dataset. |

## Start a new run

Copy the required results before you remove the old container.
The remove command deletes results that remain only in the container.

Remove the old container:

```sh
docker rm actoralign-bench-run
```

Create and start a new container:

```sh
docker create \
  --name actoralign-bench-run \
  -e PYTHONUNBUFFERED=1 \
  actoralign-bench run all
docker start actoralign-bench-run
```

## Remove all benchmark Docker data

Copy the required results first.

```sh
docker stop --timeout 30 actoralign-bench-run
docker rm actoralign-bench-run
docker image rm actoralign-bench
```
