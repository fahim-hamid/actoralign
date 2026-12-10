#!/usr/bin/env python3
"""Benchmark runner for the paper set described in PLAN.md and listed in benchmark.toml.

    benchmark.py paper     [ID|NAME ...] [--quick] [--plan] [--force] [--cpu N] [--no-gate]
    benchmark.py tables    [--quick]
    benchmark.py status    [--quick]
    benchmark.py kernels   CASE ... [--repetitions N] [--min-time S] [--cpu N] [--validate]
    benchmark.py executors CASE ... [--repetitions N] [--min-time S]

`paper` validates the kernel cases, runs the chosen experiments (all nine by default), skips what
is already measured, and writes one CSV per experiment under tables/. `--quick` runs the same
plumbing on the first 8 records of every input with one repetition; it is not a measurement.

A kernel CASE is dataset/mode/gaps/kernel/width/batchN[/trace], an executor CASE is
dataset/mode/gaps/direct|pool/tN/batchN; a field may list alternatives separated by commas.

Results live in benchmark-results/<commit>/ (or quick/): metadata.json, inputs/, raw/, tables/.
Every measurement is appended to a CSV under raw/ the moment it finishes.
"""

import argparse
import csv
import itertools
import json
import os
import pathlib
import platform
import shutil
import signal
import statistics
import subprocess
import sys
import tempfile
import threading
import time
import tomllib

ROOT = pathlib.Path(__file__).resolve().parents[1]
CONFIG = pathlib.Path(__file__).with_name("benchmark.toml")
RESULTS = ROOT / "benchmark-results" / "unset"
QUICK = False
COMMIT = "unknown"

SCORE_ONLY = str(2**31 - 1)
SCORING = {"linear": (2, -1, -2, -2), "affine": (2, -1, -5, -1)}
OURS = ("striped", "scan", "antidiagonal", "interseq", "automatic")
BYTE_KERNELS = ("striped", "interseq", "automatic")
QUICK_RECORDS = 8
RUN_FIELDS = ["key", "dataset", "tool", "mode", "gaps", "stage", "threads", "batch", "placement", "cpus",
              "queries", "targets", "cells", "trial", "warmup", "wall_s", "cpu_user_s", "cpu_sys_s",
              "max_rss_bytes", "gcups", "returncode", "status", "other_load", "commit", "time", "command"]
KERNEL_FIELDS = ["suite", "case", "dataset", "mode", "gaps", "kernel", "width", "batch", "trace", "threads",
                 "cells", "repetition", "iterations", "real_ms", "cpu_ms", "gcups", "batches", "traced",
                 "saturated", "cpu", "other_load", "commit", "run"]
FAILURE_FIELDS = ["time", "harness", "key", "status", "detail"]
TABLE_FIELDS = ["experiment", "commit", "harness", "dataset", "queries", "targets", "cells", "tool", "executor",
                "kernel", "width", "mode", "gaps", "stage", "threads", "batch", "trace", "placement", "cpus",
                "status", "reason", "n", "gcups_median", "gcups_min", "gcups_max", "wall_median_s", "wall_min_s",
                "wall_max_s", "cpu_median_s", "cpu_utilisation", "cells_per_cpu_s", "max_rss_bytes", "saturated",
                "traced", "batches", "cpu", "other_load"]
STALL_SECONDS = 60
HEARTBEAT_SECONDS = 30

# ---------------------------------------------------------------- environment

def output_of(command, timeout=10):
    """Standard output of a command that succeeded, else an empty string."""
    try:
        done = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired):
        return ""
    return done.stdout.strip() if done.returncode == 0 else ""


def read_text(path):
    try:
        return pathlib.Path(path).read_text().strip()
    except OSError:
        return ""


def commit_id():
    """The image's commit, else git's; a tree with uncommitted changes gets its own results."""
    baked = os.environ.get("ACTORALIGN_COMMIT", "")
    if baked:
        return baked
    head = output_of(["git", "-C", str(ROOT), "rev-parse", "HEAD"])
    if not head:
        return "unknown"
    dirty = output_of(["git", "-C", str(ROOT), "status", "--porcelain", "--untracked-files=no"])
    return head[:12] + ("-dirty" if dirty else "")


def cpu_model():
    for line in read_text("/proc/cpuinfo").splitlines():
        if line.startswith("model name"):
            return line.split(":", 1)[1].strip()
    return output_of(["sysctl", "-n", "machdep.cpu.brand_string"]) or platform.processor()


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


def format_cpuset(cpus):
    parts, cpus = [], sorted(cpus)
    for _, run in itertools.groupby(enumerate(cpus), lambda pair: pair[1] - pair[0]):
        run = [cpu for _, cpu in run]
        parts.append(str(run[0]) if len(run) == 1 else f"{run[0]}-{run[-1]}")
    return ",".join(parts)


def physical_cores():
    """{package: [cpu, ...]} with the first hardware thread of every allowed core, from sysfs."""
    packages, allowed = {}, set(allowed_cpus())
    for cpu in sorted(allowed):
        base = pathlib.Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        siblings = read_text(base / "thread_siblings_list")
        package = read_text(base / "physical_package_id")
        if not siblings or not package:
            return {}
        if cpu == min(set(parse_cpuset(siblings)) & allowed):
            packages.setdefault(int(package), []).append(cpu)
    return packages


def placement_cpus(placement, threads):
    """CPU list for `threads` workers packed on one socket or split evenly over two; None if impossible."""
    packages = sorted(physical_cores().items())
    if placement == "packed" and packages and len(packages[0][1]) >= threads:
        return format_cpuset(packages[0][1][:threads])
    if placement == "split" and len(packages) >= 2 and threads % 2 == 0 and \
            all(len(cores) >= threads // 2 for _, cores in packages[:2]):
        return format_cpuset(packages[0][1][:threads // 2] + packages[1][1][:threads // 2])
    return None


def cpu_times():
    """{cpu: (busy, total)} in jiffies from /proc/stat; empty where there is none."""
    times = {}
    for line in read_text("/proc/stat").splitlines():
        fields = line.split()
        if fields[0].startswith("cpu") and fields[0] != "cpu":
            values = [int(value) for value in fields[1:9]]
            times[int(fields[0][3:])] = (sum(values) - values[3] - values[4], sum(values))
    return times


def cpu_load(seconds=0.25):
    """{cpu: busy fraction} of every CPU of the machine over a short window."""
    before = cpu_times()
    time.sleep(seconds if before else 0)
    after = cpu_times()
    return {cpu: (after[cpu][0] - before[cpu][0]) / max(after[cpu][1] - before[cpu][1], 1) for cpu in before}


def core_load(cpu, load):
    """Load of the busiest hardware thread of the CPU's core: a busy sibling halves the core."""
    siblings = read_text(f"/sys/devices/system/cpu/cpu{cpu}/topology/thread_siblings_list")
    return max(load.get(sibling, 0.0) for sibling in (parse_cpuset(siblings) if siblings else [cpu]))


def idle_core(preferred=None):
    """An allowed physical core with nothing else on it or on its sibling, the preferred one when
    it qualifies; the machine is shared and other users' jobs wander. None off Linux."""
    load = cpu_load()
    cores = [cpu for cpus in physical_cores().values() for cpu in cpus]
    if not load or not cores:
        return preferred
    for cpu in [preferred, 8] + cores:
        if cpu in cores and core_load(cpu, load) < 0.1:
            return cpu
    return min(cores, key=lambda cpu: core_load(cpu, load))


def other_load():
    """Busy CPUs on the whole machine right now, as a count; our own children are not running."""
    return round(sum(cpu_load().values()), 2)


def find_binary(name, environment=None):
    configured = os.environ.get(environment) if environment else None
    for candidate in [configured, *(str(ROOT / d / name) for d in ("build-bench", "build"))]:
        if candidate and pathlib.Path(candidate).is_file():
            return str(pathlib.Path(candidate).resolve())
    return shutil.which(name) or ""


def tool_paths():
    return {"actoralign": find_binary("actoralign", "ACTORALIGN_BINARY"),
            "actoralign-bench": find_binary("actoralign-bench", "ACTORALIGN_BENCH"),
            "actoralign-executors": find_binary("actoralign-executors", "ACTORALIGN_EXECUTORS"),
            "sw-actors": find_binary("swActor"), "parasail": find_binary("parasail_aligner"),
            "seqan": find_binary("seqan-bench"), "swipe": find_binary("swipe"),
            "makeblastdb": find_binary("makeblastdb")}


def write_metadata():
    """Everything needed to say what was measured where; the image adds build-info.json."""
    RESULTS.mkdir(parents=True, exist_ok=True)
    build = read_text(ROOT / "build-bench" / "build-info.json")
    packages = physical_cores()
    meta = {"time": time.strftime("%Y-%m-%dT%H:%M:%S%z"), "commit": COMMIT, "quick": QUICK,
            "host": platform.node(), "platform": platform.platform(), "kernel": platform.release(),
            "cpu": cpu_model(), "allowed_cpus": format_cpuset(allowed_cpus()),
            "sockets": len(packages), "physical_cores": sum(len(cores) for cores in packages.values()),
            "busy_cpus": format_cpuset(cpu for cpu, busy in cpu_load(1.0).items() if busy > 0.5),
            "governor": read_text("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor"),
            "boost": read_text("/sys/devices/system/cpu/cpufreq/boost"),
            "scoring": SCORING, "build": json.loads(build) if build else {}, "tools": tool_paths()}
    (RESULTS / "metadata.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta


def print_header(meta):
    print(f"host {meta['host']}  cpu {meta['cpu']}  allowed cpus {meta['allowed_cpus']}  governor {meta['governor'] or '?'}")
    print(f"commit {meta['commit']}{'  QUICK (plumbing only, not a measurement)' if QUICK else ''}  results {RESULTS}")
    if meta["busy_cpus"]:
        print(f"WARNING: other processes keep CPUs {meta['busy_cpus']} busy. Kernel cases move to an idle core; "
              "multi-threaded rows record the load in other_load and are not clean while it is above zero.")
    for name, value in meta["build"].items():
        print(f"  {name:<20} {value}")
    for name, path in meta["tools"].items():
        print(f"  {name:<20} {path or '(missing)'}")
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


def prepare_side(source, count, path):
    """Put the first `count` records of `source` (all when 0) at `path`; return (records, bases, longest)."""
    records = fasta_records(source)
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.is_symlink() or path.exists():
        path.unlink()
    if count and count < len(records):
        records = records[:count]
        path.write_text("".join(f"{name}\n{bases}\n" for name, bases in records))
    else:
        path.symlink_to(source)
    return len(records), sum(len(bases) for _, bases in records), max(len(bases) for _, bases in records)


def prepare_dataset(name, spec, cache={}):
    """Materialise a dataset as inputs/<name>_query.fasta and inputs/<name>_target.fasta."""
    if name in cache:
        return cache[name]
    stem = spec.get("pair")
    query = ROOT / (f"{stem}_query.fasta" if stem else spec.get("query", spec.get("fasta")))
    target = ROOT / (f"{stem}_target.fasta" if stem else spec.get("target", spec.get("fasta")))
    limit = QUICK_RECORDS if QUICK else 0
    counts = [min(filter(None, (spec.get(side, 0), limit)), default=0) for side in ("queries", "targets")]
    data = {"query": RESULTS / "inputs" / f"{name}_query.fasta", "target": RESULTS / "inputs" / f"{name}_target.fasta"}
    data["queries"], query_bases, query_longest = prepare_side(query, counts[0], data["query"])
    data["targets"], target_bases, target_longest = prepare_side(target, counts[1], data["target"])
    data["cells"] = query_bases * target_bases
    data["largest_pair"] = query_longest * target_longest
    cache[name] = data
    return data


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
    return str(RESULTS / "inputs" / f"{pathlib.Path(target).stem}_blastdb" / "db")


def prepare_blast_database(tools, target):
    """SWIPE reads a version 4 BLAST database. makeblastdb refuses identifiers over 50 characters,
    so the database is built from a copy with numbered identifiers. Returns an error text or None."""
    prefix = pathlib.Path(blast_database(target))
    if prefix.with_suffix(".nsq").exists():
        return None
    prefix.parent.mkdir(parents=True, exist_ok=True)
    renamed = prefix.parent / "input.fasta"
    renamed.write_text("".join(f">s{index:06d}\n{bases}\n" for index, (_, bases) in enumerate(fasta_records(target), 1)))
    done = subprocess.run([tools["makeblastdb"], "-in", str(renamed), "-dbtype", "nucl", "-out", str(prefix),
                           "-parse_seqids", "-blastdb_version", "4"], capture_output=True, text=True)
    return (done.stdout + done.stderr).strip().splitlines()[-1] if done.returncode else None


def tool_supports(tool, gaps):
    return tool != "sw-actors" or gaps == "linear"


def tool_command(tool, tools, data, gaps, threads):
    """Local alignment with traceback in each alternative program."""
    match, mismatch, gap_open, gap_extend = SCORING[gaps]
    open_first, extend = -gap_open, -gap_extend
    query, target = str(data["query"]), str(data["target"])
    if tool == "sw-actors":
        return [tools[tool], "-Q", query, "-S", target, "-O", os.devnull, "-A", str(threads), "-m", str(match),
                "-M", str(mismatch), "-g", str(gap_open), "-R", "1", "-C", "1", f"--caf.scheduler.max-threads={threads}"]
    if tool == "parasail":
        return [tools[tool], "-a", "sw_trace_striped_16", "-d", "-x", "-o", str(open_first), "-e", str(extend),
                "-M", str(match), "-X", str(-mismatch), "-t", str(threads), "-f", target, "-q", query,
                "-g", os.devnull, "-O", "SAM"]
    if tool == "seqan":
        return [tools[tool], "--query", query, "--target", target, "--output", os.devnull, "--threads", str(threads),
                "--gap-open", str(gap_open - gap_extend), "--gap-extend", str(gap_extend)]
    if tool == "swipe":
        return [tools[tool], "-p", "0", "-S", "1", "-i", query, "-d", blast_database(target), "-r", str(match),
                "-q", str(mismatch), "-G", str(open_first - extend), "-E", str(extend), "-a", str(threads),
                "-v", str(data["targets"]), "-b", str(data["targets"]), "-e", "1e300", "-c", "0", "-o", os.devnull]
    raise ValueError(tool)


# ------------------------------------------------------------------ expansion

def load_config(path=CONFIG):
    return tomllib.loads(path.read_text())


def bench_capabilities(tools):
    """Libraries compiled into actoralign-bench: {name: (modes, gap models)}; None when it is not built."""
    if not tools["actoralign-bench"]:
        return None
    libs = {}
    for line in output_of([tools["actoralign-bench"], "--list=1"]).splitlines():
        fields = line.split()
        if fields[:1] == ["lib"]:
            libs[fields[1]] = (fields[2].split(","), fields[3].split(","))
    return libs


def expand_cases(pattern):
    """'a/b,c/d' is ['a/b/d', 'a/c/d']."""
    return ["/".join(choice) for choice in itertools.product(*(field.split(",") for field in pattern.split("/")))]


def case_item(case):
    """Fields of a kernel or executor case name."""
    parts = case.split("/")
    if parts[3] in ("direct", "pool"):
        return {"harness": "executors", "key": case, "dataset": parts[0], "mode": parts[1], "gaps": parts[2],
                "executor": parts[3], "threads": int(parts[4].removeprefix("t")), "batch": int(parts[5].removeprefix("batch"))}
    return {"harness": "kernels", "key": case, "dataset": parts[0], "mode": parts[1], "gaps": parts[2], "kernel": parts[3],
            "width": parts[4], "batch": int(parts[5].removeprefix("batch")), "trace": int(len(parts) > 6), "threads": 1}


def quick_threads(threads, available):
    """The smallest and the largest count of the list, clamped to this machine."""
    return sorted({min(min(threads), available), min(max(threads), available)})


def expand_part(part, tools, libs, available):
    """Items of one part: a key, its fields, and a status with a reason when it cannot run here."""
    harness = part["harness"]
    threads_list = part.get("threads", [1])
    if QUICK:
        threads_list = quick_threads(threads_list, available)
    for dataset, mode, gaps in itertools.product(part.get("datasets", []), part.get("modes", []), part.get("gaps", [])):
        if harness == "kernels":
            for kernel, width, batch, trace in itertools.product(part["kernels"], part.get("widths", ["auto"]),
                                                                 part.get("batch", [0]), part.get("trace", [False])):
                ours = kernel in OURS
                if not ours and (width != "auto" or batch or trace):
                    continue
                if width == "i8" and (mode != "local" or kernel not in BYTE_KERNELS or trace):
                    continue
                name = f"{dataset}/{mode}/{gaps}/{kernel}/{width if ours else 'lib'}/batch{batch}{'/trace' if trace else ''}"
                item = case_item(name) | ({"repetitions": part["repetitions"]} if "repetitions" in part else {})
                if libs is None:
                    item |= {"status": "unavailable", "reason": "actoralign-bench is not built"}
                elif not ours and kernel not in libs:
                    item |= {"status": "unavailable", "reason": "library not compiled in"}
                elif not ours and (mode not in libs[kernel][0] or gaps not in libs[kernel][1]):
                    item |= {"status": "unsupported", "reason": "the library has no such mode or gap model"}
                yield item
        elif harness == "executors":
            for threads, batch in itertools.product(threads_list, part.get("batch", [0])):
                item = case_item(f"{dataset}/{mode}/{gaps}/{'direct' if threads == 1 else 'pool'}/t{threads}/batch{batch}")
                item |= {"repetitions": part["repetitions"]} if "repetitions" in part else {}
                if not tools["actoralign-executors"]:
                    item |= {"status": "unavailable", "reason": "actoralign-executors is not built"}
                elif threads > available:
                    item |= {"status": "unavailable", "reason": f"{threads} threads, {available} CPUs allowed"}
                yield item
        elif harness == "process":
            for threads, placement, stage, batch, tool in itertools.product(
                    threads_list, part.get("placement", [""]), part["stages"], part.get("batch", [0]),
                    part.get("tools", ["actoralign"])):
                key = f"{dataset}/{tool}/{mode}/{gaps}/{stage}/t{threads}/b{batch}{'/' + placement if placement else ''}"
                item = {"harness": "process", "key": key, "dataset": dataset, "tool": tool, "mode": mode, "gaps": gaps,
                        "stage": stage, "threads": threads, "batch": batch, "placement": placement, "cpus": "",
                        "repeat": 1 if QUICK else part.get("repeat", 5)}
                if placement:
                    item["cpus"] = placement_cpus(placement, threads) or ""
                if not tool_supports(tool, gaps):
                    item |= {"status": "unsupported", "reason": "the program has no such gap model"}
                elif not tools.get(tool) or (tool == "swipe" and not tools["makeblastdb"]):
                    item |= {"status": "unavailable", "reason": f"{tool} is not installed"}
                elif threads > available:
                    item |= {"status": "unavailable", "reason": f"{threads} threads, {available} CPUs allowed"}
                elif placement and not item["cpus"]:
                    item |= {"status": "unavailable", "reason": f"no {placement} placement of {threads} cores here"}
                yield item


def expand(config, selected, tools):
    """[(experiment, [item, ...])] for the selected experiments (all when empty), in id order."""
    libs = bench_capabilities(tools)
    available = len(allowed_cpus())
    known = {str(e["id"]) for e in config["experiment"]} | {e["name"] for e in config["experiment"]}
    if set(selected) - known:
        sys.exit(f"unknown experiment {', '.join(sorted(set(selected) - known))}; one of {', '.join(sorted(known))}")
    plan = []
    for experiment in sorted(config["experiment"], key=lambda e: e["id"]):
        if selected and str(experiment["id"]) not in selected and experiment["name"] not in selected:
            continue
        items = [item for part in experiment["part"] for item in expand_part(part, tools, libs, available)]
        plan.append((experiment, items))
    return plan


# ------------------------------------------------------------------ measuring

def child_usage(pid):
    """CPU seconds and resident bytes of a running child, or None when unavailable."""
    try:
        if sys.platform == "linux":
            fields = pathlib.Path(f"/proc/{pid}/stat").read_text().rsplit(")", 1)[1].split()
            ticks = os.sysconf("SC_CLK_TCK")
            return (int(fields[11]) + int(fields[12])) / ticks, int(fields[21]) * os.sysconf("SC_PAGE_SIZE")
        clock, rss = output_of(["ps", "-o", "cputime=,rss=", "-p", str(pid)], timeout=2).split()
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
        self.key = self.label = ""

    def start(self, key, label):
        self.key, self.label = key, label
        self.last_heartbeat = time.monotonic()

    def tick(self, elapsed, usage, estimate, stalled):
        cpu, rss = usage or (None, None)
        detail = f"cpu {cpu:.0f}s  rss {rss / 2**20:.0f} MiB" if usage else "no usage info"
        eta_run = f"~{format_seconds(estimate)}" if estimate else "?"
        line = (f"  [{self.done + 1}/{self.total}] {self.label}  {format_seconds(elapsed)} of {eta_run}  {detail}"
                f"  remaining {format_seconds(self.remaining_estimate)}{'  STALLED' if stalled else ''}")
        status = {"key": self.key, "label": self.label, "elapsed_s": round(elapsed, 1), "estimate_s": round(estimate, 1),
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


def measure(command, cpuset, estimate, progress, floor_limit=600.0, stdout=None, close_stdin=False):
    """Run one child; return wall, rusage, return code, status text and the last stderr lines."""
    limit = max(floor_limit, 20 * estimate)

    def preexec():
        if cpuset and hasattr(os, "sched_setaffinity"):
            os.sched_setaffinity(0, parse_cpuset(cpuset))
        if close_stdin:
            os.close(0)

    # A thread blocks in wait4 and stamps the end, so the wall time does not depend on how often
    # the loop below looks.
    ended = {}

    def reap(pid):
        _, ended["status"], ended["rusage"] = os.wait4(pid, 0)
        ended["time"] = time.monotonic()

    with tempfile.TemporaryFile() as errors:
        start = time.monotonic()
        process = subprocess.Popen(command, stdout=stdout or subprocess.DEVNULL, stderr=errors, preexec_fn=preexec)
        reaper = threading.Thread(target=reap, args=(process.pid,))
        reaper.start()
        status, last_cpu, last_advance, last_tick = "ok", -1.0, start, start
        while reaper.is_alive():
            reaper.join(0.25)
            now = time.monotonic()
            if not reaper.is_alive() or now - last_tick < 1:
                continue
            last_tick = now
            usage = child_usage(process.pid)
            if usage and usage[0] > last_cpu:
                last_cpu, last_advance = usage[0], now
            progress.tick(now - start, usage, estimate, now - last_advance > STALL_SECONDS)
            if now - start > limit and status == "ok":
                process.send_signal(signal.SIGKILL)
                status = f"killed after {format_seconds(limit)}"
        wall, wait_status, rusage = ended["time"] - start, ended["status"], ended["rusage"]
        process.returncode = os.waitstatus_to_exitcode(wait_status)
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


def write_csv(path, rows, fields=None):
    """Floats are written with six significant digits."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fields = fields or list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fields, extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({key: f"{value:.6g}" if isinstance(value, float) else value for key, value in row.items()})


def record_failure(harness, key, status, detail):
    append_row(RESULTS / "raw" / "failures.csv", FAILURE_FIELDS,
               {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "harness": harness, "key": key, "status": status,
                "detail": " | ".join(detail)})
    print(f"    FAILED {key}: {status}")
    for line in detail:
        print(f"      {line}")


def trace_memory_short(job):
    """Why a job cannot trace back here, or None: a non-local trace table is one byte per cell of
    the pair, one table per worker."""
    if job["harness"] != "process" or job["stage"] == "score" or job["mode"] == "local":
        return None
    need = job["threads"] * job["data"]["largest_pair"]
    have = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    if need <= 0.8 * have:
        return None
    return f"skipped: traceback needs about {need / 2**30:.0f} GiB, this machine has {have / 2**30:.0f} GiB"


def latest_bench_rows(rows):
    """{case: rows of its most recent run}; older runs of a case stay in kernels.csv."""
    cases = {}
    for row in rows:
        cases.setdefault(row["case"], []).append(row)
    return {case: [r for r in reps if r["run"] == max(x["run"] for x in reps)] for case, reps in cases.items()}


def ok_trials(rows):
    trials = {}
    for row in rows:
        if row["warmup"] == "0" and row["returncode"] == "0":
            trials.setdefault(row["key"], []).append(row)
    return trials


# ----------------------------------------------------------------- the suites

def run_bench(item, data, tools, cpu, repetitions, min_time, estimate, progress):
    """One kernel or executor case in its own process; every repetition becomes a row of kernels.csv."""
    suite = item["harness"]
    binary = tools["actoralign-bench" if suite == "kernels" else "actoralign-executors"]
    with tempfile.NamedTemporaryFile(suffix=".json", delete=False) as handle:
        json_path = pathlib.Path(handle.name)
    command = [binary, f"--dataset={RESULTS / 'inputs'}", f"--case={item['key']}",
               f"--benchmark_repetitions={repetitions}", f"--benchmark_min_time={min_time}s",
               f"--benchmark_out={json_path}", "--benchmark_out_format=json"]
    if suite == "kernels" and not cpu["fixed"]:
        cpu["cpu"] = idle_core(cpu["cpu"])
    pinned = str(cpu["cpu"]) if suite == "kernels" and cpu["cpu"] is not None else ""
    load = other_load()
    progress.start(item["key"], f"{repetitions} repetitions")
    sample = measure(command, pinned, estimate, progress, floor_limit=1800.0)
    try:
        rows = [row for row in json.loads(json_path.read_text()).get("benchmarks", []) if row.get("run_type") == "iteration"]
    except (OSError, ValueError):
        rows = []
    json_path.unlink(missing_ok=True)
    if sample["returncode"] or not rows:
        progress.finish(f"  [{progress.done + 1}/{progress.total}] {item['key']}")
        record_failure(suite, item["key"], sample["status"] if sample["returncode"] else "no rows", sample["stderr"])
        return None
    run_id = time.strftime("%Y-%m-%dT%H:%M:%S")
    for row in rows:
        append_row(RESULTS / "raw" / "kernels.csv", KERNEL_FIELDS,
                   {"suite": suite, "case": item["key"], **item, "kernel": item.get("kernel", item.get("executor")),
                    "width": item.get("width", "auto"), "trace": item.get("trace", 0), "cells": data["cells"],
                    "repetition": row.get("repetition_index", 0), "iterations": row["iterations"],
                    "real_ms": row["real_time"], "cpu_ms": row["cpu_time"], "gcups": row["items_per_second"] / 1e9,
                    "batches": row.get("batches", ""), "traced": row.get("traced", ""),
                    "saturated": row.get("saturated", ""), "cpu": pinned, "other_load": load, "commit": COMMIT,
                    "run": run_id})
    rates = [row["items_per_second"] / 1e9 for row in rows]
    progress.finish(f"  [{progress.done + 1}/{progress.total}] {item['key']:<72} {statistics.median(rates):9.3f} GCUPS"
                    f"  ({min(rates):.3f} to {max(rates):.3f}, n {len(rates)})")
    return statistics.median(rates)


def run_process(item, data, command, tools, missing, estimate, progress):
    """A warm-up and `missing` timed trials of one program configuration, each a fresh process."""
    print(f"  [{progress.done + 1}/{progress.total}] {item['key']}  cells {data['cells']:.3e}\n    {' '.join(command)}", flush=True)
    error = prepare_blast_database(tools, data["target"]) if item["tool"] == "swipe" else None
    if error:
        record_failure("process", item["key"], "makeblastdb failed", [error])
        return None
    rate, load = None, other_load()
    # A warm-up buys nothing when one trial already lasts a minute.
    for trial in range(0 if QUICK or estimate >= 60 else -1, missing):
        label = "warm-up" if trial < 0 else f"trial {trial + 1}/{missing}"
        progress.start(item["key"], label)
        # parasail_aligner takes any readable standard input as a third sequence file and refuses.
        sample = measure(command, item["cpus"], estimate, progress, close_stdin=item["tool"] == "parasail")
        rate = data["cells"] / sample["wall_s"] / 1e9
        append_row(RESULTS / "raw" / "runs.csv", RUN_FIELDS,
                   {**item, **data, **sample, "trial": trial + 1, "warmup": int(trial < 0), "gcups": rate,
                    "other_load": load, "commit": COMMIT, "time": time.strftime("%Y-%m-%dT%H:%M:%S"), "command": " ".join(command)})
        progress.finish(f"    {label}: {rate:9.3f} GCUPS  wall {sample['wall_s']:8.2f}s  cpu {sample['cpu_user_s'] + sample['cpu_sys_s']:8.1f}s"
                        f"  rss {sample['max_rss_bytes'] / 2**20:6.0f} MiB  {sample['status']}")
        if sample["returncode"]:
            record_failure("process", item["key"], sample["status"], sample["stderr"])
            return None
        estimate = sample["wall_s"]
    return rate


def validate(cases, tools, cpu, progress):
    """The gate: every pending kernel case against a reference kernel of another layout at 32 bits."""
    gated_path = RESULTS / "raw" / "gate.txt"
    gated = set(read_text(gated_path).splitlines())
    cases = [case for case in cases if case not in gated]
    if not cases:
        return True
    log = RESULTS / "raw" / "gate.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    print(f"validating {len(cases)} kernel cases (log {log})", flush=True)
    progress.start("gate", f"validating {len(cases)} cases")
    with log.open("a") as handle:
        sample = measure([tools["actoralign-bench"], f"--dataset={RESULTS / 'inputs'}", "--validate=1",
                          *(f"--case={case}" for case in cases)], str(cpu) if cpu is not None else "",
                         len(cases) * 3.0, progress, floor_limit=3600.0, stdout=handle)
    progress.finish(f"  gate: {sample['status']} in {format_seconds(sample['wall_s'])}")
    if sample["returncode"]:
        for line in log.read_text().splitlines():
            if "FAIL" in line or "expected" in line:
                print(f"    {line}")
        for line in sample["stderr"]:
            print(f"    {line}")
        return False
    with gated_path.open("a") as handle:
        handle.writelines(f"{case}\n" for case in cases)
    return True


# GCUPS per thread seen on one Zen 3 core; only seeds for estimates before anything is measured.
SEED_RATES = {"actoralign": 12.0, "parasail": 0.65, "sw-actors": 0.58, "swipe": 0.2, "seqan": 0.085}


def default_rate(item):
    if item["harness"] == "kernels":
        return 0.3 if item["kernel"] == "wfa2" else 2.0 if item["kernel"] not in OURS else 10.0
    return SEED_RATES[item.get("tool", "actoralign")] * item["threads"] * (1 if item["threads"] == 1 else 0.8)


def command_paper(arguments):
    meta = write_metadata()
    print_header(meta)
    tools = meta["tools"]
    config = load_config(arguments.config)
    plan = expand(config, arguments.experiments, tools)
    repetitions, min_time = (1, 0.05) if QUICK else (arguments.repetitions, arguments.min_time)
    # The kernel suite's core: the given one, else an idle core chosen again before every case.
    cpu = {"cpu": arguments.cpu, "fixed": arguments.cpu is not None}

    bench_done = {} if arguments.force else latest_bench_rows(read_rows(RESULTS / "raw" / "kernels.csv"))
    trials_done = {} if arguments.force else ok_trials(read_rows(RESULTS / "raw" / "runs.csv"))
    # Estimates come from this commit's rows, else from a quick run beside it, else from a guess.
    quick = RESULTS.parent / "quick" / "raw"
    # Quick rows mean something where the tiny input still dominates the time: single-core kernel
    # cases, and process trials of two seconds or more.
    rates = {case: statistics.median(float(r["gcups"]) for r in rows)
             for case, rows in latest_bench_rows(read_rows(quick / "kernels.csv")).items() if rows[0]["suite"] == "kernels"}
    rates |= {key: statistics.median(float(r["gcups"]) for r in rows)
              for key, rows in ok_trials(read_rows(quick / "runs.csv")).items()
              if min(float(r["wall_s"]) for r in rows) >= 2}
    rates |= {case: statistics.median(float(r["gcups"]) for r in rows) for case, rows in bench_done.items()}
    rates |= {key: statistics.median(float(r["gcups"]) for r in rows) for key, rows in trials_done.items()}
    jobs = {}
    for experiment, items in plan:
        counts = {}
        for item in items:
            state = item.get("status", "")
            if not state and item["harness"] == "process":
                missing = item["repeat"] - len(trials_done.get(item["key"], []))
                state = "done" if missing <= 0 else "pending"
                if missing > 0:
                    job = jobs.setdefault(("process", item["key"]), item | {"missing": 0})
                    job["missing"] = max(missing, job["missing"])
            elif not state:
                wanted = repetitions if QUICK else item.get("repetitions", repetitions)
                state = "done" if len(bench_done.get(item["key"], [])) >= wanted else "pending"
                if state == "pending":
                    jobs.setdefault((item["harness"], item["key"]), item)
            counts[state] = counts.get(state, 0) + 1
        print(f"experiment {experiment['id']:>2} {experiment['name']:<9} " +
              "  ".join(f"{count} {state}" for state, count in sorted(counts.items())))
    jobs = list(jobs.values())
    for job in jobs:
        job["data"] = prepare_dataset(job["dataset"], config["datasets"][job["dataset"]])
        rate = rates.get(job["key"], default_rate(job))
        once = job["data"]["cells"] / rate / 1e9
        job["repetitions"] = repetitions if QUICK else job.get("repetitions", repetitions)
        job["estimate"] = once if job["harness"] == "process" else job["repetitions"] * max(min_time, once) * 1.3 + 0.5
        warmup = job["estimate"] < 60 and not QUICK
        job["total"] = job["estimate"] * (job.get("missing", 0) + warmup if job["harness"] == "process" else 1)
    for job in [job for job in jobs if trace_memory_short(job)]:
        print(f"  {job['key']}: {trace_memory_short(job)}")
        if not arguments.plan:
            append_row(RESULTS / "raw" / "failures.csv", FAILURE_FIELDS,
                       {"time": time.strftime("%Y-%m-%dT%H:%M:%S"), "harness": "process", "key": job["key"],
                        "status": trace_memory_short(job), "detail": ""})
    jobs = [job for job in jobs if not trace_memory_short(job)]
    total = sum(job["total"] for job in jobs)
    print(f"{len(jobs)} jobs pending, estimated {format_seconds(total)}")
    if arguments.plan:
        for job in jobs:
            print(f"  {job['harness']:<9} {job['key']:<76} cells {job['data']['cells']:.2e}  ~{format_seconds(job['total'])}")
        for harness in sorted({job["harness"] for job in jobs}):
            print(f"  {harness:<9} total ~{format_seconds(sum(job['total'] for job in jobs if job['harness'] == harness))}")
        return
    progress = Progress(len(jobs))
    kernel_cases = [job["key"] for job in jobs if job["harness"] == "kernels"]
    if kernel_cases and not arguments.no_gate and not validate(kernel_cases, tools, cpu["cpu"], progress):
        sys.exit("validation failed; nothing was timed")
    failed, remaining = 0, total
    for job in jobs:
        progress.remaining_estimate = remaining
        if job["harness"] == "process":
            data = job["data"]
            command = (actoralign_command(tools, data, job["mode"], job["gaps"], job["stage"], job["threads"], job["batch"])
                       if job["tool"] == "actoralign" else tool_command(job["tool"], tools, data, job["gaps"], job["threads"]))
            result = run_process(job, data, command, tools, job["missing"], job["estimate"], progress)
        else:
            result = run_bench(job, job["data"], tools, cpu, job["repetitions"], min_time, job["estimate"], progress)
        failed += result is None
        remaining -= job["total"]
        progress.done += 1
    (RESULTS / "status.json").write_text(json.dumps({"done": progress.done, "total": progress.total, "finished": True}) + "\n")
    command_tables(arguments)
    if failed:
        sys.exit(f"{failed} jobs failed; see {RESULTS / 'raw' / 'failures.csv'}")


def command_suite(arguments):
    """Ad hoc kernel or executor cases; rows go to the same kernels.csv."""
    meta = write_metadata()
    tools, config = meta["tools"], load_config(arguments.config)
    items = [case_item(case) for pattern in arguments.cases for case in expand_cases(pattern)]
    for item in items:
        item["data"] = prepare_dataset(item["dataset"], config["datasets"][item["dataset"]])
    progress = Progress(len(items))
    cpu = {"cpu": arguments.cpu, "fixed": arguments.cpu is not None}
    if arguments.suite == "kernels" and arguments.validate and \
            not validate([item["key"] for item in items], tools, arguments.cpu, progress):
        sys.exit("validation failed")
    for item in items:
        item["harness"] = arguments.suite
        run_bench(item, item["data"], tools, cpu, arguments.repetitions, arguments.min_time, 5.0, progress)
        progress.done += 1


# --------------------------------------------------------------------- tables

def bench_stats(rows):
    rates = [float(row["gcups"]) for row in rows]
    first = rows[0]
    stats = {"n": len(rates), "gcups_median": statistics.median(rates), "gcups_min": min(rates), "gcups_max": max(rates),
             "cells": first["cells"], "batches": first["batches"], "traced": first["traced"], "saturated": first["saturated"],
             "cpu": first.get("cpu", ""), "other_load": max(float(row.get("other_load") or 0) for row in rows)}
    return stats | ({"saturated": statistics.median(float(row["saturated"]) for row in rows)} if first["saturated"] else {})


def trial_stats(rows):
    walls = [float(row["wall_s"]) for row in rows]
    cpu = statistics.median(float(row["cpu_user_s"]) + float(row["cpu_sys_s"]) for row in rows)
    cells, wall = float(rows[0]["cells"]), statistics.median(walls)
    return {"n": len(rows), "queries": rows[0]["queries"], "targets": rows[0]["targets"], "cells": rows[0]["cells"],
            "cpus": rows[0]["cpus"], "gcups_median": cells / wall / 1e9, "gcups_min": cells / max(walls) / 1e9,
            "gcups_max": cells / min(walls) / 1e9, "wall_median_s": wall, "wall_min_s": min(walls), "wall_max_s": max(walls),
            "cpu_median_s": cpu, "cpu_utilisation": cpu / wall, "cells_per_cpu_s": cells / cpu if cpu else "",
            "max_rss_bytes": max(int(row["max_rss_bytes"]) for row in rows),
            "other_load": max(float(row.get("other_load") or 0) for row in rows)}


def measured(row):
    return row["status"] == "ok"


def relate(rows, group, base, column, scale=lambda row: 1):
    """row[column] = gcups of the row over gcups of the group's base row, divided by scale(row)."""
    bases = {group(row): row for row in rows if measured(row) and base(row)}
    for row in rows:
        reference = bases.get(group(row))
        if measured(row) and reference:
            row[column] = row["gcups_median"] / reference["gcups_median"] / scale(row)


def extra_grid(rows, raw):
    relate(rows, lambda r: (r["mode"], r["gaps"]), lambda r: r["kernel"] == "scan", "speedup_over_scan")


def extra_length(rows, raw):
    for row in rows:
        row["length"] = row["dataset"].removeprefix("pair_") if row["dataset"].startswith("pair_") else ""


def extra_identity(rows, raw):
    for row in rows:
        row["identity"] = row["dataset"].removeprefix("identity_")


def extra_scaling(rows, raw):
    family = lambda r: (r["harness"], r["dataset"], r["mode"], r["gaps"], r.get("stage", ""))
    relate(rows, family, lambda r: r["threads"] == 1, "speedup")
    relate(rows, family, lambda r: r["threads"] == 1, "efficiency", lambda r: r["threads"])
    for row in rows:
        row["executor"] = "caf" if row["harness"] == "process" else row["executor"]


def extra_overhead(rows, raw):
    startup = {(r["dataset"].removesuffix("-q1"), r["threads"]): r["wall_median_s"]
               for r in rows if measured(r) and r["dataset"].endswith("-q1")}
    for row in rows:
        row["executor"] = "caf" if row["harness"] == "process" else row["executor"]
        row["family"] = row["dataset"].split("-q")[0]
        base = None if row["dataset"].endswith("-q1") else startup.get((row["family"], row["threads"]))
        if measured(row) and row["harness"] == "process" and base is not None and row["wall_median_s"] > base:
            row["startup_s"] = base
            row["gcups_net"] = float(row["cells"]) / (row["wall_median_s"] - base) / 1e9


def extra_program(rows, raw):
    for row in rows:
        if measured(row):
            row["tcups"] = row["gcups_median"] / 1000


def extra_tools(rows, raw):
    relate(rows, lambda r: (r["dataset"], r["gaps"], r["threads"]), lambda r: r["tool"] == "actoralign",
           "relative_to_actoralign")


EXTRAS = {"grid": extra_grid, "length": extra_length, "identity": extra_identity, "scaling": extra_scaling,
          "overhead": extra_overhead, "program": extra_program, "tools": extra_tools}


def command_tables(arguments):
    """tables/eNN_name.csv: one row per case of the experiment, measured or with the reason it is not."""
    raw, tables = RESULTS / "raw", RESULTS / "tables"
    bench = latest_bench_rows(read_rows(raw / "kernels.csv"))
    trials = ok_trials(read_rows(raw / "runs.csv"))
    failures = {(row["harness"], row["key"]): row["status"] for row in read_rows(raw / "failures.csv")}
    print(f"\ntables in {tables}")
    for experiment, items in expand(load_config(arguments.config), [], tool_paths()):
        rows = []
        for item in items:
            row = {"experiment": experiment["name"], "commit": COMMIT, **item}
            samples = trials.get(item["key"]) if item["harness"] == "process" else bench.get(item["key"])
            if samples:
                row |= trial_stats(samples) if item["harness"] == "process" else bench_stats(samples)
                row |= {"status": "ok", "reason": ""}
            elif (item["harness"], item["key"]) in failures:
                row |= {"status": "failed", "reason": failures[(item["harness"], item["key"])]}
            else:
                row.setdefault("status", "pending")
            rows.append(row)
        EXTRAS.get(experiment["name"], lambda rows, raw: None)(rows, raw)
        extra = [key for key in dict.fromkeys(key for row in rows for key in row)
                 if key not in TABLE_FIELDS and key not in ("key", "repeat", "repetitions", "id")]
        fields = [field for field in TABLE_FIELDS + extra if any(row.get(field, "") != "" for row in rows)]
        name = f"e{experiment['id']:02d}_{experiment['name']}.csv"
        write_csv(tables / name, rows, fields)
        states = {}
        for row in rows:
            states[row["status"]] = states.get(row["status"], 0) + 1
        print(f"  {name:<22} {len(rows):4d} rows  " + "  ".join(f"{count} {state}" for state, count in sorted(states.items())))


# --------------------------------------------------------------------- status

def command_status(arguments):
    path = RESULTS / "status.json"
    if not path.exists():
        sys.exit(f"no {path}; nothing has run")
    status = json.loads(path.read_text())
    if status.get("finished"):
        print(f"finished: {status['done']}/{status['total']} jobs")
        return
    age = time.time() - time.mktime(time.strptime(status["time"][:19], "%Y-%m-%dT%H:%M:%S"))
    print(f"{status['key']}  {status['label']}  elapsed {format_seconds(status['elapsed_s'])} of ~{format_seconds(status['estimate_s'])}")
    print(f"done {status['done']}/{status['total']}  remaining ~{format_seconds(status['remaining_s'])}  "
          f"cpu {status['cpu_s']}  rss {(status['rss_bytes'] or 0) / 2**20:.0f} MiB  "
          f"{'STALLED  ' if status['stalled'] else ''}status age {age:.0f}s")


# ----------------------------------------------------------------------- main

def main():
    global RESULTS, QUICK, COMMIT
    shared = argparse.ArgumentParser(add_help=False)
    shared.add_argument("--quick", action="store_true", help="first 8 records, one repetition, results in quick/")
    shared.add_argument("--results", type=pathlib.Path, help="results directory (default benchmark-results/<commit>)")
    shared.add_argument("--config", type=pathlib.Path, default=CONFIG)
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    commands = parser.add_subparsers(dest="command", required=True)

    paper = commands.add_parser("paper", parents=[shared], help="run the paper experiments and write the tables")
    paper.add_argument("experiments", nargs="*", help="experiment ids or names; default all")
    paper.add_argument("--plan", action="store_true", help="list the pending jobs with estimates, run nothing")
    paper.add_argument("--force", action="store_true", help="measure again what is already measured")
    paper.add_argument("--no-gate", action="store_true", help="skip the validation gate")
    paper.add_argument("--cpu", type=int, help="CPU of the kernel suite (default: an idle core, chosen per case)")
    paper.add_argument("--repetitions", type=int, default=5, help="kernel and executor repetitions")
    paper.add_argument("--min-time", type=float, default=0.5, help="seconds per repetition")
    paper.set_defaults(handler=command_paper)
    for suite in ("kernels", "executors"):
        sub = commands.add_parser(suite, parents=[shared], help=f"run {suite} cases by name")
        sub.add_argument("cases", nargs="+")
        sub.add_argument("--repetitions", type=int, default=5)
        sub.add_argument("--min-time", type=float, default=0.5, help="seconds per repetition")
        sub.add_argument("--cpu", type=int, help="pin the kernel suite to one CPU")
        sub.add_argument("--validate", action="store_true", help="validate the kernel cases first")
        sub.set_defaults(handler=command_suite, suite=suite)
    commands.add_parser("tables", parents=[shared], help="write tables/ from raw/").set_defaults(handler=command_tables)
    commands.add_parser("status", parents=[shared], help="print the running benchmark's status").set_defaults(handler=command_status)
    arguments = parser.parse_args()
    QUICK = arguments.quick
    COMMIT = commit_id()
    RESULTS = (arguments.results or ROOT / "benchmark-results" / ("quick" if QUICK else COMMIT)).resolve()
    arguments.handler(arguments)


if __name__ == "__main__":
    main()
