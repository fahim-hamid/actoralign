#!/usr/bin/env python3
"""Benchmark runner: kernel suites, fresh-process runs, hardware counters, summaries.

    benchmark.py kernels   [--filter RE] [--repetitions N] [--cpu N] [--validate RE]
    benchmark.py executors [--filter RE] [--repetitions N]
    benchmark.py run       [EXPERIMENT ...] [--only TEXT] [--force] [--plan] [--repeat N]
    benchmark.py counters  --filter RE [--container NAME] [--cpu N] [--seconds S]
    benchmark.py status
    benchmark.py summary

Every measurement is appended to a CSV file under benchmark-results/ the moment it finishes.
"""

import argparse
import csv
import json
import os
import pathlib
import platform
import re
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import time
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark-results"
CONFIG = pathlib.Path(__file__).with_name("benchmark.toml")
SCORE_ONLY = str(2**31 - 1)
SCORING = {"linear": (2, -1, -2, -2), "affine": (2, -1, -5, -1)}
RUN_FIELDS = ["experiment", "key", "dataset", "tool", "mode", "gaps", "stage", "threads", "batch", "cpuset",
              "queries", "targets", "cells", "trial", "warmup", "wall_s", "cpu_user_s", "cpu_sys_s",
              "max_rss_bytes", "gcups", "returncode", "status", "command"]
KERNEL_FIELDS = ["suite", "case", "dataset", "mode", "gaps", "kernel", "width", "batch", "trace", "threads",
                 "repetition", "iterations", "real_ms", "cpu_ms", "gcups", "batches", "traced", "run"]
COUNTER_FIELDS = ["case", "event", "value", "seconds", "rate_per_s", "enabled_fraction"]
STALL_SECONDS = 60
HEARTBEAT_SECONDS = 30


# ---------------------------------------------------------------- environment

def shell_output(command, timeout=10):
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
        return (done.stdout + done.stderr).strip()
    except (OSError, subprocess.TimeoutExpired):
        return ""


def cpu_model():
    cpuinfo = pathlib.Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="replace").splitlines():
            if line.startswith("model name"):
                return line.split(":", 1)[1].strip()
    return shell_output(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor()


def allowed_cpus():
    if hasattr(os, "sched_getaffinity"):
        return sorted(os.sched_getaffinity(0))
    return list(range(os.cpu_count() or 1))


def parse_cpuset(text):
    cpus = set()
    for part in text.split(","):
        low, _, high = part.partition("-")
        cpus.update(range(int(low), int(high or low) + 1))
    return sorted(cpus)


def find_binary(name, environment=None):
    configured = os.environ.get(environment) if environment else None
    for candidate in [configured, *(str(ROOT / d / name) for d in ("build-bench", "build"))]:
        if candidate and pathlib.Path(candidate).is_file():
            return str(pathlib.Path(candidate).resolve())
    return shutil.which(name) or name


def tool_paths():
    return {"actoralign": find_binary("actoralign", "ACTORALIGN_BINARY"), "sw-actors": find_binary("swActor"),
            "parasail": find_binary("parasail_aligner"), "seqan": find_binary("seqan-bench"),
            "swipe": find_binary("swipe"), "blast": find_binary("blastn"), "makeblastdb": find_binary("makeblastdb")}


def write_metadata():
    RESULTS.mkdir(exist_ok=True)
    meta = {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "host": platform.node(), "platform": platform.platform(),
            "cpu": cpu_model(), "cpus": allowed_cpus(), "git": shell_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"]),
            "git_dirty": bool(shell_output(["git", "-C", str(ROOT), "status", "--short"])), "tools": tool_paths()}
    (RESULTS / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta


def print_header(meta):
    print(f"host {meta['host']}  cpu {meta['cpu']}  allowed cpus {len(meta['cpus'])}")
    print(f"git {meta['git'][:12]}{' (dirty)' if meta['git_dirty'] else ''}  results {RESULTS}")
    for name, path in meta["tools"].items():
        print(f"  {name:<12} {path}{'' if pathlib.Path(path).is_file() else '  (missing)'}")
    sys.stdout.flush()


# ------------------------------------------------------------------- datasets

def fasta_records(path):
    records, name, parts = [], None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None:
                    records.append((name, "".join(parts)))
                name, parts = line.rstrip("\n"), []
            else:
                parts.append(line.strip())
    if name is not None:
        records.append((name, "".join(parts)))
    return records


def subset_fasta(source, count, cache={}):
    """Return (path, record count, base count) for the first `count` records of `source`."""
    key = (str(source), count)
    if key in cache:
        return cache[key]
    records = fasta_records(source)
    if count and count < len(records):
        records = records[:count]
        path = RESULTS / "prepared" / f"{pathlib.Path(source).stem}_first{count}.fasta"
        path.parent.mkdir(parents=True, exist_ok=True)
        if not path.exists():
            with open(path, "w") as handle:
                for name, bases in records:
                    handle.write(f"{name}\n{bases}\n")
    else:
        path = pathlib.Path(source)
    cache[key] = (path, len(records), sum(len(bases) for _, bases in records))
    return cache[key]


def resolve_dataset(spec, queries=None):
    query = ROOT / spec.get("query", spec.get("fasta"))
    target = ROOT / spec.get("target", spec.get("fasta"))
    query_path, query_count, query_bases = subset_fasta(query, queries or spec.get("queries", 0))
    target_path, target_count, target_bases = subset_fasta(target, spec.get("targets", 0))
    return {"query": query_path, "target": target_path, "queries": query_count, "targets": target_count,
            "cells": query_bases * target_bases}


# ------------------------------------------------------------------- commands

def actoralign_command(tools, data, mode, gaps, stage, threads, batch):
    match, mismatch, gap_open, gap_extend = SCORING[gaps]
    command = [tools["actoralign"], "--query", str(data["query"]), "--target", str(data["target"]),
               "--output", os.devnull, "--threads", str(threads), "--mode", mode, "--max-batch-size", str(batch),
               "--match", str(match), "--mismatch", str(mismatch)]
    command += ["--gap", str(gap_open)] if gaps == "linear" else ["--gap-open", str(gap_open), "--gap-extend", str(gap_extend)]
    if stage == "score":
        return command + ["--output-format", "paf", "--score-threshold", SCORE_ONLY]
    return command + ["--output-format", stage]


def blast_database(target):
    return str(RESULTS / "prepared" / f"{pathlib.Path(target).stem}_blastdb" / "db")


def prepare_blast_database(tools, target):
    prefix = pathlib.Path(blast_database(target))
    if prefix.with_suffix(".ndb").exists():
        return
    prefix.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run([tools["makeblastdb"], "-in", str(target), "-dbtype", "nucl", "-out", str(prefix),
                    "-parse_seqids", "-blastdb_version", "4"], check=True, capture_output=True)


def tool_command(tool, tools, data, gaps, threads):
    """Local alignment commands of the alternative tools; None when the tool cannot run the case."""
    match, mismatch, gap_open, gap_extend = SCORING[gaps]
    open_first, extend = -gap_open, -gap_extend
    query, target = str(data["query"]), str(data["target"])
    if tool == "sw-actors":
        if gaps != "linear":
            return None
        return [tools[tool], "-Q", query, "-S", target, "-O", os.devnull, "-A", str(threads), "-m", str(match),
                "-M", str(mismatch), "-g", str(gap_open), "-R", "1", "-C", "1", f"--caf.scheduler.max-threads={threads}"]
    if tool == "parasail":
        return [tools[tool], "-a", "sw_trace_striped_16", "-d", "-x", "-o", str(open_first), "-e", str(extend),
                "-M", str(match), "-X", str(-mismatch), "-t", str(threads), "-f", target, "-q", query,
                "-g", os.devnull, "-O", "SAM"]
    if tool == "seqan":
        return [tools[tool], "--query", query, "--target", target, "--output", os.devnull, "--threads", str(threads),
                "--gap-open", str(gap_open - gap_extend), "--gap-extend", str(gap_extend)]
    database = blast_database(target)
    if tool == "swipe":
        return [tools[tool], "-p", "0", "-S", "1", "-i", query, "-d", database, "-r", str(match), "-q", str(mismatch),
                "-G", str(open_first - extend), "-E", str(extend), "-a", str(threads), "-v", str(data["targets"]),
                "-b", str(data["targets"]), "-e", "1e300", "-c", "0", "-o", os.devnull]
    if tool == "blast":
        return [tools[tool], "-query", query, "-db", database, "-out", os.devnull, "-num_threads", str(threads),
                "-task", "blastn", "-reward", str(match), "-penalty", str(mismatch), "-gapopen", str(open_first - extend),
                "-gapextend", str(extend), "-evalue", "1e300", "-max_target_seqs", str(data["targets"])]
    raise ValueError(tool)


# ----------------------------------------------------------------- run planning

def load_config(path):
    return tomllib.loads(path.read_text())


def plan_runs(config, names, tools, available):
    runs = []
    for experiment in config["experiment"]:
        if names and experiment["name"] not in names:
            continue
        for dataset in experiment["datasets"]:
            spec = config["datasets"][dataset]
            for threads in experiment["threads"]:
                if threads > available:
                    continue
                per_thread = experiment.get("queries_per_thread")
                data = resolve_dataset(spec, per_thread * threads if per_thread else None)
                for cpuset in experiment.get("cpusets", [""]):
                    if cpuset and (threads > len(parse_cpuset(cpuset)) or not set(parse_cpuset(cpuset)) <= set(allowed_cpus())):
                        print(f"skipping cpuset {cpuset} for {threads} threads: not within the allowed CPUs")
                        continue
                    for mode in experiment["modes"]:
                        for gaps in experiment["gaps"]:
                            for stage in experiment["stages"]:
                                for batch in experiment.get("batch", [0]):
                                    for tool in experiment.get("tools", ["actoralign"]):
                                        if tool == "actoralign":
                                            command = actoralign_command(tools, data, mode, gaps, stage, threads, batch)
                                        elif mode != "local" or batch:
                                            continue
                                        else:
                                            command = tool_command(tool, tools, data, gaps, threads)
                                        if command is None:
                                            continue
                                        key = f"{experiment['name']}/{dataset}/{tool}/{mode}/{gaps}/{stage}/t{threads}/b{batch}"
                                        if cpuset:
                                            key += f"/cpus{cpuset}"
                                        runs.append({"experiment": experiment["name"], "key": key, "dataset": dataset,
                                                     "tool": tool, "mode": mode, "gaps": gaps, "stage": stage,
                                                     "threads": threads, "batch": batch, "cpuset": cpuset,
                                                     "queries": data["queries"], "targets": data["targets"],
                                                     "target_path": str(data["target"]),
                                                     "cells": data["cells"], "repeat": experiment.get("repeat", 5),
                                                     "command": command})
    return runs


# ------------------------------------------------------------------ measuring

def child_usage(pid):
    """CPU seconds and resident bytes of a running child, or None when unavailable."""
    try:
        if sys.platform == "linux":
            fields = pathlib.Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
            ticks = os.sysconf("SC_CLK_TCK")
            cpu = (int(fields[11]) + int(fields[12])) / ticks
            rss = int(fields[21]) * os.sysconf("SC_PAGE_SIZE")
            return cpu, rss
        text = shell_output(["ps", "-o", "cputime=,rss=", "-p", str(pid)], timeout=2)
        clock, rss = text.split()
        parts = [float(part) for part in clock.split(":")]
        return sum(part * 60**index for index, part in enumerate(reversed(parts))), int(rss) * 1024
    except (OSError, ValueError, IndexError):
        return None


def format_seconds(seconds):
    seconds = int(seconds)
    if seconds < 3600:
        return f"{seconds // 60:d}:{seconds % 60:02d}"
    return f"{seconds // 3600:d}:{seconds // 60 % 60:02d}:{seconds % 60:02d}"


class Progress:
    """Status line on a terminal, heartbeat lines otherwise, and status.json for remote checks."""

    def __init__(self, total):
        self.total = total
        self.done = 0
        self.tty = sys.stdout.isatty()
        self.last_heartbeat = 0.0
        self.remaining_estimate = 0.0

    def start(self, index, run, trial, repeat):
        self.index, self.run, self.trial, self.repeat = index, run, trial, repeat
        self.last_heartbeat = time.monotonic()

    def tick(self, elapsed, usage, estimate, stalled):
        cpu, rss = usage or (None, None)
        detail = f"cpu {cpu:.0f}s  rss {rss / 2**20:.0f} MiB" if usage else "no usage info"
        eta_run = f"~{format_seconds(estimate)}" if estimate else "?"
        eta_all = format_seconds(self.remaining_estimate)
        label = "warm-up" if self.trial == 0 else f"trial {self.trial}/{self.repeat}"
        line = (f"  [{self.index}/{self.total}] {label}  {format_seconds(elapsed)} of {eta_run}  {detail}"
                f"  remaining {eta_all}{'  STALLED' if stalled else ''}")
        status = {"key": self.run["key"], "trial": self.trial, "elapsed_s": round(elapsed, 1), "estimate_s": round(estimate, 1),
                  "cpu_s": cpu, "rss_bytes": rss, "stalled": stalled, "done": self.done, "total": self.total,
                  "remaining_s": round(self.remaining_estimate), "time": time.strftime("%Y-%m-%dT%H:%M:%S%z")}
        (RESULTS / "status.json").write_text(json.dumps(status) + "\n")
        if self.tty:
            print("\r\033[K" + line[:shutil.get_terminal_size().columns - 1], end="", flush=True)
        elif time.monotonic() - self.last_heartbeat >= HEARTBEAT_SECONDS:
            print(line, flush=True)
            self.last_heartbeat = time.monotonic()

    def finish(self, text):
        if self.tty:
            print("\r\033[K", end="")
        print(text, flush=True)


def measure(command, cpuset, estimate, progress):
    """Run one child; return wall, rusage, return code, status text and the last stderr lines."""
    limit = max(600.0, 20 * estimate) if estimate else 3600.0
    preexec = (lambda: os.sched_setaffinity(0, parse_cpuset(cpuset))) if cpuset and hasattr(os, "sched_setaffinity") else None
    with tempfile.TemporaryFile() as errors:
        start = time.monotonic()
        process = subprocess.Popen(command, stdout=subprocess.DEVNULL, stderr=errors, preexec_fn=preexec)
        status, last_cpu, last_advance, usage = "ok", -1.0, start, None
        while True:
            pid, wait_status, rusage = os.wait4(process.pid, os.WNOHANG)
            if pid:
                break
            time.sleep(0.25)
            now = time.monotonic()
            if int(now - start) != int(now - start - 0.25) or usage is None:
                usage = child_usage(process.pid)
                if usage and usage[0] > last_cpu:
                    last_cpu, last_advance = usage[0], now
                stalled = now - last_advance > STALL_SECONDS
                progress.tick(now - start, usage, estimate, stalled)
                if now - start > limit:
                    process.send_signal(signal.SIGKILL)
                    status = f"killed after {format_seconds(limit)}"
        wall = time.monotonic() - start
        errors.seek(0)
        tail = errors.read().decode(errors="replace").strip().splitlines()[-3:]
    code = os.waitstatus_to_exitcode(wait_status)
    if code and status == "ok":
        status = f"exit {code}"
    scale = 1 if sys.platform == "darwin" else 1024
    return {"wall_s": wall, "cpu_user_s": rusage.ru_utime, "cpu_sys_s": rusage.ru_stime,
            "max_rss_bytes": rusage.ru_maxrss * scale, "returncode": code, "status": status, "stderr": tail}


def append_row(path, fields, row):
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        with path.open(newline="") as handle:
            header = next(csv.reader(handle), [])
        if header != fields:
            stale = path.with_suffix(f".{time.strftime('%Y%m%dT%H%M%S')}.csv")
            path.rename(stale)
            print(f"column layout changed; moved the old file to {stale}")
    new = not path.exists()
    with path.open("a", newline="") as handle:
        writer = csv.DictWriter(handle, fields, extrasaction="ignore")
        if new:
            writer.writeheader()
        writer.writerow(row)
        handle.flush()


def read_rows(path):
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def completed_trials(rows):
    counts = {}
    for row in rows:
        if row["warmup"] == "0" and row["returncode"] == "0":
            counts[row["key"]] = counts.get(row["key"], 0) + 1
    return counts


def command_run(arguments):
    meta = write_metadata()
    print_header(meta)
    config = load_config(arguments.config)
    tools = meta["tools"]
    runs = plan_runs(config, set(arguments.experiments), tools, len(meta["cpus"]))
    if arguments.only:
        runs = [run for run in runs if any(text.lower() in run["key"].lower() for text in arguments.only)]
    path = RESULTS / "runs.csv"
    done = {} if arguments.force else completed_trials(read_rows(path))
    pending = [run for run in runs if done.get(run["key"], 0) < (arguments.repeat or run["repeat"])]
    print(f"{len(runs)} configurations, {len(pending)} pending")
    if arguments.plan:
        for run in runs:
            state = "done" if run not in pending else "pending"
            print(f"{state:<8} {run['key']}  cells {run['cells']:.3e}\n         {' '.join(run['command'])}")
        return
    progress = Progress(len(pending))
    rates = {}
    for row in read_rows(path):
        if row["returncode"] == "0" and row["warmup"] == "0":
            rates[(row["experiment"], row["threads"])] = float(row["gcups"])
    failures = []
    for index, run in enumerate(pending, 1):
        repeat = arguments.repeat or run["repeat"]
        print(f"[{index}/{len(pending)}] {run['key']}  cells {run['cells']:.3e}\n  {' '.join(run['command'])}", flush=True)
        if not pathlib.Path(run["command"][0]).is_file():
            progress.finish(f"  skipped: {run['command'][0]} is unavailable")
            failures.append((run["key"], "binary unavailable"))
            continue
        if run["tool"] in ("swipe", "blast"):
            prepare_blast_database(tools, run["target_path"])
        rate = rates.get((run["experiment"], str(run["threads"])), 8.0 * run["threads"])
        for trial in range(0, repeat + 1):
            progress.remaining_estimate = sum(
                (other["repeat"] + 1) * other["cells"] / rates.get((other["experiment"], str(other["threads"])), 8.0 * other["threads"]) / 1e9
                for other in pending[index:]) + (repeat - trial) * run["cells"] / rate / 1e9
            progress.start(index, run, trial, repeat)
            estimate = run["cells"] / rate / 1e9
            sample = measure(run["command"], run["cpuset"], estimate, progress)
            gcups = run["cells"] / sample["wall_s"] / 1e9
            row = {**run, "trial": trial, "warmup": int(trial == 0), "gcups": gcups, "command": " ".join(run["command"]), **sample}
            append_row(path, RUN_FIELDS, row)
            label = "warm-up" if trial == 0 else f"trial {trial}/{repeat}"
            progress.finish(f"  {label}: {gcups:8.3f} GCUPS  wall {sample['wall_s']:8.2f}s  cpu {sample['cpu_user_s'] + sample['cpu_sys_s']:8.1f}s"
                            f"  rss {sample['max_rss_bytes'] / 2**20:6.0f} MiB  {sample['status']}")
            if sample["returncode"]:
                for line in sample["stderr"]:
                    print(f"    {line}")
                failures.append((run["key"], sample["status"]))
                break
            rate = gcups
            rates[(run["experiment"], str(run["threads"]))] = gcups
        progress.done += 1
    (RESULTS / "status.json").write_text(json.dumps({"done": progress.done, "total": progress.total, "finished": True}) + "\n")
    if failures:
        print(f"\n{len(failures)} failed configurations:")
        for key, reason in failures:
            print(f"  {key}: {reason}")
    command_summary(arguments)


# ------------------------------------------------------------- kernel suites

def regex_escape(text):
    """Escape for std::regex (ECMAScript); re.escape would also escape '-' and '/', which it rejects."""
    return re.sub(r"([.^$*+?()\[\]{}|\\])", r"\\\1", text)


def kernel_fields(suite, name):
    parts = name.split("/")
    if suite == "executors":
        dataset, mode, gaps, executor, threads, batch = parts
        return {"dataset": dataset, "mode": mode, "gaps": gaps, "kernel": executor, "width": "auto",
                "batch": batch.removeprefix("batch"), "trace": 0, "threads": threads.removeprefix("t")}
    dataset, mode, gaps, kernel, width, batch = parts[:6]
    return {"dataset": dataset, "mode": mode, "gaps": gaps, "kernel": kernel, "width": width,
            "batch": batch.removeprefix("batch"), "trace": int(len(parts) > 6), "threads": 1}


def command_suite(arguments, suite):
    binary = find_binary("actoralign-bench" if suite == "kernels" else "actoralign-executors",
                         "ACTORALIGN_BENCH" if suite == "kernels" else "ACTORALIGN_EXECUTORS")
    meta = write_metadata()
    print_header(meta)
    pin = (lambda: os.sched_setaffinity(0, {arguments.cpu})) if arguments.cpu is not None and hasattr(os, "sched_setaffinity") else None
    if suite == "kernels" and arguments.validate:
        print(f"validating cases matching {arguments.validate!r}", flush=True)
        done = subprocess.run([binary, f"--dataset={arguments.dataset}", f"--validate={arguments.validate}"], preexec_fn=pin)
        if done.returncode:
            sys.exit("validation failed")
    listing = subprocess.run([binary, f"--dataset={arguments.dataset}", "--benchmark_list_tests=true"],
                             capture_output=True, text=True, check=True)
    cases = [name.removesuffix("/real_time") for name in listing.stdout.split()]
    cases = [name for name in cases if re.search(arguments.filter, name)]
    if not cases:
        sys.exit(f"no cases match {arguments.filter!r}")
    print(f"{len(cases)} cases, {arguments.repetitions} repetitions each", flush=True)
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as handle:
        json_path = handle.name
    selected = "^(" + "|".join(regex_escape(name) for name in cases) + ")/real_time$"
    command = [binary, f"--dataset={arguments.dataset}", f"--benchmark_filter={selected}",
               f"--benchmark_repetitions={arguments.repetitions}", "--benchmark_display_aggregates_only=true",
               f"--benchmark_out={json_path}", "--benchmark_out_format=json", f"--benchmark_min_time={arguments.min_time}s"]
    print(" ".join(command), flush=True)
    done = subprocess.run(command, preexec_fn=pin)
    rows = json.loads(pathlib.Path(json_path).read_text()).get("benchmarks", [])
    pathlib.Path(json_path).unlink()
    path = RESULTS / "kernels.csv"
    run_id = time.strftime("%Y-%m-%dT%H:%M:%S")
    for row in rows:
        if row.get("run_type") != "iteration":
            continue
        name = row["run_name"].removesuffix("/real_time")
        fields = kernel_fields(suite, name)
        append_row(path, KERNEL_FIELDS, {"suite": suite, "case": name, **fields,
                                         "repetition": row.get("repetition_index", 0), "iterations": row["iterations"],
                                         "real_ms": row["real_time"], "cpu_ms": row["cpu_time"],
                                         "gcups": row["items_per_second"] / 1e9, "batches": row.get("batches", ""),
                                         "traced": row.get("traced", ""), "run": run_id})
    print(f"appended {sum(r.get('run_type') == 'iteration' for r in rows)} rows to {path}")
    if done.returncode:
        sys.exit(done.returncode)


# ------------------------------------------------------------------ counters

def command_counters(arguments):
    binary = arguments.binary or find_binary("actoralign-bench", "ACTORALIGN_BENCH")
    prefix = ["docker", "exec", arguments.container] if arguments.container else []
    inner = [binary, f"--dataset={arguments.dataset}"]
    listing = subprocess.run(prefix + inner + ["--benchmark_list_tests=true"], capture_output=True, text=True, check=True)
    cases = [name.removesuffix("/real_time") for name in listing.stdout.split()]
    cases = [name for name in cases if re.search(arguments.filter, name)]
    taskset = ["taskset", "-c", str(arguments.cpu)] if arguments.cpu is not None else []
    print(f"{len(cases)} cases, {arguments.seconds}s of counters each, events {arguments.events}")
    path = RESULTS / "counters.csv"
    subprocess.run(prefix + ["pkill", "-f", "benchmark_min_time=600s"], capture_output=True)
    for index, case in enumerate(cases, 1):
        marker = f"--benchmark_filter=^{regex_escape(case)}/real_time$"
        child = subprocess.Popen(prefix + taskset + inner + [marker, "--benchmark_min_time=600s", "--benchmark_repetitions=1"],
                                 stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        try:
            time.sleep(arguments.warmup)
            if child.poll() is not None:
                print(f"[{index}/{len(cases)}] {case}: bench process exited early with {child.returncode}")
                continue
            pids = shell_output(["pgrep", "-f", marker]).split()
            pids = [pid for pid in pids if pid != str(child.pid)] or [str(child.pid)]
            # Counting per CPU rather than per process: the host cannot enumerate the threads of a
            # process that runs as root inside the container, and the case is pinned to that CPU.
            scope = ["-C", str(arguments.cpu)] if arguments.cpu is not None else ["-p", pids[-1]]
            perf = subprocess.run(["perf", "stat", "-x", ",", "-e", arguments.events, *scope, "--", "sleep",
                                   str(arguments.seconds)], capture_output=True, text=True)
            if perf.returncode:
                print(f"    perf failed: {perf.stderr.strip().splitlines()[-1] if perf.stderr.strip() else perf.returncode}")
        finally:
            child.kill()
            child.wait()
            # Killing the docker client leaves the process alive inside the container, and the
            # marker is a regex that never matches a command line, so kill by the fixed flag and
            # wait until the core is free before the next case starts.
            for _ in range(50):
                subprocess.run(prefix + ["pkill", "-f", "benchmark_min_time=600s"], capture_output=True)
                if not shell_output(["pgrep", "-f", "benchmark_min_time=600s"]).strip():
                    break
                time.sleep(0.2)
        print(f"[{index}/{len(cases)}] {case}")
        for line in perf.stderr.splitlines():
            parts = line.split(",")
            if len(parts) < 3 or not parts[0].strip() or parts[0].startswith("#"):
                continue
            try:
                value = float(parts[0])
            except ValueError:
                value = ""
            enabled = parts[4] if len(parts) > 4 else ""
            append_row(path, COUNTER_FIELDS, {"case": case, "event": parts[2], "value": value, "seconds": arguments.seconds,
                                              "rate_per_s": value / arguments.seconds if value != "" else "",
                                              "enabled_fraction": enabled})
            print(f"    {parts[2]:<36} {parts[0]:>16}  {enabled}%")
    print(f"wrote {path}")


# -------------------------------------------------------------------- summary

def command_status(arguments):
    path = RESULTS / "status.json"
    if not path.exists():
        sys.exit("no status.json; nothing has run")
    status = json.loads(path.read_text())
    if status.get("finished"):
        print(f"finished: {status['done']}/{status['total']} configurations")
        return
    age = time.time() - time.mktime(time.strptime(status["time"][:19], "%Y-%m-%dT%H:%M:%S"))
    print(f"{status['key']}  trial {status['trial']}  elapsed {format_seconds(status['elapsed_s'])} of ~{format_seconds(status['estimate_s'])}")
    print(f"done {status['done']}/{status['total']}  remaining ~{format_seconds(status['remaining_s'])}  "
          f"cpu {status['cpu_s']}  rss {(status['rss_bytes'] or 0) / 2**20:.0f} MiB  "
          f"{'STALLED  ' if status['stalled'] else ''}status age {age:.0f}s")


def summarize_runs(rows):
    groups = {}
    for row in rows:
        if row["warmup"] != "0" or row["returncode"] != "0":
            continue
        groups.setdefault(row["key"], []).append(row)
    summary = []
    for key, trials in sorted(groups.items()):
        first = trials[0]
        walls = [float(t["wall_s"]) for t in trials]
        cpu = [float(t["cpu_user_s"]) + float(t["cpu_sys_s"]) for t in trials]
        summary.append({field: first[field] for field in RUN_FIELDS[:13]} | {
            "trials": len(trials), "wall_median_s": statistics.median(walls), "wall_min_s": min(walls), "wall_max_s": max(walls),
            "gcups_median": float(first["cells"]) / statistics.median(walls) / 1e9,
            "cpu_median_s": statistics.median(cpu), "max_rss_bytes": max(int(t["max_rss_bytes"]) for t in trials),
            "cpu_utilisation": statistics.median(cpu) / statistics.median(walls),
            "cells_per_cpu_s": float(first["cells"]) / statistics.median(cpu) if statistics.median(cpu) else ""})
    by_key = {row["key"]: row for row in summary}
    for row in summary:
        base = by_key.get(re.sub(r"/t\d+/", "/t1/", row["key"]))
        threads = int(row["threads"])
        if base and threads > 1 and float(base["cells"]) == float(row["cells"]):
            row["speedup"] = base["wall_median_s"] / row["wall_median_s"]
            row["efficiency"] = row["speedup"] / threads
        elif base and threads > 1:
            row["speedup"] = (float(row["cells"]) / row["wall_median_s"]) / (float(base["cells"]) / base["wall_median_s"])
            row["efficiency"] = row["speedup"] / threads
        else:
            row["speedup"] = row["efficiency"] = ""
    return summary


def summarize_kernels(rows):
    """One row per case from its most recent run only; older runs of the same case stay in kernels.csv."""
    groups = {}
    for row in rows:
        groups.setdefault((row["suite"], row["case"]), []).append(row)
    summary = []
    for (suite, case), reps in sorted(groups.items()):
        latest = max(r.get("run", "") for r in reps)
        reps = [r for r in reps if r.get("run", "") == latest]
        gcups = [float(r["gcups"]) for r in reps]
        summary.append({field: reps[0][field] for field in KERNEL_FIELDS[:10]} | {
            "repetitions": len(reps), "gcups_median": statistics.median(gcups), "gcups_min": min(gcups), "gcups_max": max(gcups),
            "real_ms_median": statistics.median(float(r["real_ms"]) for r in reps), "batches": reps[0]["batches"],
            "traced": reps[0]["traced"], "run": latest})
    return summary


def write_csv(path, rows):
    if not rows:
        return
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def command_summary(arguments):
    runs = summarize_runs(read_rows(RESULTS / "runs.csv"))
    write_csv(RESULTS / "summary.csv", runs)
    kernels = summarize_kernels(read_rows(RESULTS / "kernels.csv"))
    write_csv(RESULTS / "kernels_summary.csv", kernels)
    if runs:
        print(f"\n{'configuration':<82} {'GCUPS':>9} {'wall s':>9} {'cpu s':>9} {'RSS MiB':>8} {'speedup':>8} {'eff':>6}")
        for row in runs:
            speedup = f"{row['speedup']:8.2f}" if row["speedup"] != "" else f"{'':>8}"
            efficiency = f"{row['efficiency']:6.2f}" if row["efficiency"] != "" else f"{'':>6}"
            print(f"{row['key']:<82} {row['gcups_median']:9.3f} {row['wall_median_s']:9.2f} {row['cpu_median_s']:9.1f} "
                  f"{row['max_rss_bytes'] / 2**20:8.0f} {speedup} {efficiency}")
    if kernels:
        print(f"\n{'case':<80} {'GCUPS':>9} {'min':>9} {'max':>9}")
        for row in kernels:
            print(f"{row['case']:<80} {row['gcups_median']:9.3f} {row['gcups_min']:9.3f} {row['gcups_max']:9.3f}")


# ----------------------------------------------------------------------- main

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)
    for suite in ("kernels", "executors"):
        sub = commands.add_parser(suite, help=f"run the {suite} Google Benchmark suite")
        sub.add_argument("--filter", default=".", help="regular expression over the case names")
        sub.add_argument("--repetitions", type=int, default=5)
        sub.add_argument("--min-time", type=float, default=0.5, help="seconds per repetition")
        sub.add_argument("--cpu", type=int, help="pin the suite to one CPU")
        sub.add_argument("--dataset", default=str(ROOT / "dataset" / "kernels"))
        if suite == "kernels":
            sub.add_argument("--validate", help="regular expression of cases to validate first, or 'all'")
        sub.set_defaults(handler=lambda a, s=suite: command_suite(a, s))
    run = commands.add_parser("run", help="time fresh processes from benchmark.toml")
    run.add_argument("experiments", nargs="*", help="experiment names; default all")
    run.add_argument("--config", type=pathlib.Path, default=CONFIG)
    run.add_argument("--only", action="append", help="select configurations whose key contains this text")
    run.add_argument("--repeat", type=int, help="override the timed trials per configuration")
    run.add_argument("--force", action="store_true", help="repeat completed configurations")
    run.add_argument("--plan", action="store_true", help="list configurations without running")
    run.set_defaults(handler=command_run)
    counters = commands.add_parser("counters", help="perf stat attached to kernel cases (host perf)")
    counters.add_argument("--filter", required=True)
    counters.add_argument("--container", help="docker container running the bench binary")
    counters.add_argument("--binary", help="bench binary path (inside the container when --container is given)")
    counters.add_argument("--cpu", type=int, help="taskset CPU for the bench process")
    counters.add_argument("--seconds", type=float, default=10)
    counters.add_argument("--warmup", type=float, default=3, help="seconds before counting starts")
    counters.add_argument("--events", default="cycles,instructions,branches,branch-misses,L1-dcache-loads,L1-dcache-load-misses,"
                          "ls_bad_status2.stli_other,ls_misal_loads.ma64,ls_dispatch.ld_dispatch,ls_dispatch.store_dispatch")
    counters.add_argument("--dataset", default=str(ROOT / "dataset" / "kernels"))
    counters.set_defaults(handler=command_counters)
    commands.add_parser("status", help="print the running benchmark's status").set_defaults(handler=command_status)
    commands.add_parser("summary", help="write summary.csv and kernels_summary.csv").set_defaults(handler=command_summary)
    arguments = parser.parse_args()
    arguments.handler(arguments)


if __name__ == "__main__":
    main()
