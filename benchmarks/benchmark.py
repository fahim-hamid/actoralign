#!/usr/bin/env python3

import argparse
import csv
import datetime
import hashlib
import json
import os
import pathlib
import platform
import shutil
import statistics
import subprocess
import sys
import time
import tomllib


ROOT = pathlib.Path(__file__).resolve().parents[1]
BENCHMARKS = pathlib.Path(__file__).resolve().parent
KERNEL_DATA = ROOT / "dataset" / "kernels"
KERNELS = ("interseq", "striped", "scan", "antidiagonal", "scalar")
TOOLS = ("actoralign", "sw-actors", "parasail", "seqan", "swipe", "blast")
DEFAULT_CONFIG = BENCHMARKS / "benchmark.toml"
RESULTS = ROOT / "benchmark-results"
NULL_OUTPUT = os.devnull


def sha256_bytes(value):
    return hashlib.sha256(value).hexdigest()


def sha256_file(path):
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    os.replace(temporary, path)


def command_output(command, timeout=10, allow_failure=False):
    try:
        completed = subprocess.run(
            command,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=timeout,
            check=False,
        )
        return completed.stdout.strip() if completed.returncode == 0 or allow_failure else ""
    except (OSError, subprocess.TimeoutExpired):
        return ""


def allowed_cpus():
    if hasattr(os, "sched_getaffinity"):
        return sorted(os.sched_getaffinity(0))
    return list(range(os.cpu_count() or 1))


def cpu_model():
    cpuinfo = pathlib.Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="replace").splitlines():
            if line.lower().startswith(("model name", "hardware")):
                return line.split(":", 1)[1].strip()
    if platform.system() == "Darwin":
        value = command_output(["sysctl", "-n", "machdep.cpu.brand_string"])
        if value:
            return value
        value = command_output(["sysctl", "-n", "hw.model"])
        if value:
            return value
    return platform.processor() or platform.machine()


def cpu_features():
    cpuinfo = pathlib.Path("/proc/cpuinfo")
    if cpuinfo.exists():
        for line in cpuinfo.read_text(errors="replace").splitlines():
            if line.lower().startswith(("flags", "features")):
                return sorted(set(line.split(":", 1)[1].split()))
    if platform.system() == "Darwin":
        features = []
        for key in ("machdep.cpu.features", "machdep.cpu.leaf7_features"):
            features.extend(command_output(["sysctl", "-n", key]).lower().split())
        optional = command_output(["sysctl", "-a"])
        for line in optional.splitlines():
            if "hw.optional.arm.FEAT_" in line and line.rstrip().endswith(": 1"):
                features.append(line.split(":", 1)[0].removeprefix("hw.optional.arm.").lower())
        return sorted(set(features))
    return []


def physical_core_count(cpus):
    cores = set()
    for cpu in cpus:
        topology = pathlib.Path(f"/sys/devices/system/cpu/cpu{cpu}/topology")
        try:
            package = (topology / "physical_package_id").read_text().strip()
            core = (topology / "core_id").read_text().strip()
            cores.add((package, core))
        except OSError:
            pass
    if cores:
        return len(cores)
    if platform.system() == "Darwin":
        value = command_output(["sysctl", "-n", "hw.physicalcpu"])
        if value.isdigit():
            return int(value)
    return None


def memory_metadata():
    total = None
    meminfo = pathlib.Path("/proc/meminfo")
    if meminfo.exists():
        for line in meminfo.read_text(errors="replace").splitlines():
            if line.startswith("MemTotal:"):
                total = int(line.split()[1]) * 1024
                break
    elif platform.system() == "Darwin":
        value = command_output(["sysctl", "-n", "hw.memsize"])
        total = int(value) if value.isdigit() else None

    cgroup = {}
    for name in ("memory.max", "cpu.max", "cpuset.cpus.effective"):
        path = pathlib.Path("/sys/fs/cgroup") / name
        try:
            cgroup[name] = path.read_text().strip()
        except OSError:
            pass
    return {"total_bytes": total, "cgroup": cgroup}


def find_actoralign():
    configured = os.environ.get("ACTORALIGN_BINARY")
    candidates = [
        pathlib.Path(configured) if configured else None,
        ROOT / "build-bench" / "actoralign",
        ROOT / "build-metrics" / "actoralign",
        ROOT / "build" / "actoralign",
    ]
    for candidate in candidates:
        if candidate and candidate.is_file() and os.access(candidate, os.X_OK):
            return candidate.resolve()
    found = shutil.which("actoralign")
    return pathlib.Path(found).resolve() if found else ROOT / "build-bench" / "actoralign"


def tool_paths():
    names = {
        "actoralign": str(find_actoralign()),
        "sw-actors": "swActor",
        "parasail": "parasail_aligner",
        "seqan": "seqan-bench",
        "swipe": "swipe",
        "blast": "blastn",
        "makeblastdb": "makeblastdb",
    }
    result = {}
    for name, value in names.items():
        path = pathlib.Path(value)
        if path.parent != pathlib.Path(".") or path.is_absolute():
            result[name] = path.resolve()
        else:
            found = shutil.which(value)
            result[name] = pathlib.Path(found).resolve() if found else path
    return result


def compiler_metadata(actoralign):
    cache = actoralign.parent / "CMakeCache.txt"
    cmake = {}
    if cache.exists():
        wanted = {
            "CMAKE_BUILD_TYPE",
            "CMAKE_CXX_COMPILER",
            "CMAKE_CXX_COMPILER_VERSION",
            "CMAKE_CXX_FLAGS",
            "CMAKE_CXX_FLAGS_RELEASE",
        }
        for line in cache.read_text(errors="replace").splitlines():
            if "=" not in line or ":" not in line.split("=", 1)[0]:
                continue
            key = line.split(":", 1)[0]
            if key in wanted:
                cmake[key] = line.split("=", 1)[1]
    compiler = cmake.get("CMAKE_CXX_COMPILER") or os.environ.get("CXX")
    if not compiler:
        compiler = shutil.which("clang++-23") or shutil.which("clang++") or shutil.which("c++")
    version = command_output([compiler, "--version"]) if compiler else ""
    native_target = ""
    if compiler:
        native_target = command_output(
            [compiler, "-march=native", "-###", "-E", "-x", "c++", NULL_OUTPUT], timeout=10
        )
    return {
        "path": str(compiler or ""),
        "version": version,
        "native_target": native_target,
        "cmake": cmake,
    }


def tool_version(name, path):
    commands = {
        "actoralign": [str(path), "--help"],
        "sw-actors": [str(path), "--help"],
        "parasail": [str(path), "-h"],
        "seqan": [str(path), "--version"],
        "swipe": [str(path), "-h"],
        "blast": [str(path), "-version"],
        "makeblastdb": [str(path), "-version"],
    }
    output = command_output(commands[name], timeout=5, allow_failure=True) if path.is_file() else ""
    return output[:4096]


def machine_metadata(config_path, config_bytes, paths):
    cpus = allowed_cpus()
    actoralign = paths["actoralign"]
    tools = {}
    for name, path in paths.items():
        tools[name] = {
            "path": str(path),
            "available": path.is_file() and os.access(path, os.X_OK),
            "sha256": sha256_file(path) if path.is_file() else None,
            "version": tool_version(name, path)
            if name in {"actoralign", "sw-actors", "parasail", "seqan", "swipe", "blast", "makeblastdb"}
            else "",
        }
    git_commit = command_output(["git", "-C", str(ROOT), "rev-parse", "HEAD"])
    git_status = command_output(["git", "-C", str(ROOT), "status", "--short"])
    metadata = {
        "schema": 1,
        "created_at": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "config": str(config_path),
        "config_sha256": sha256_bytes(config_bytes),
        "git": {"commit": git_commit, "dirty": bool(git_status), "status": git_status},
        "system": {
            "hostname": platform.node(),
            "platform": platform.platform(),
            "kernel": platform.release(),
            "architecture": platform.machine(),
            "python": platform.python_version(),
            "container": pathlib.Path("/.dockerenv").exists(),
            "memory": memory_metadata(),
        },
        "cpu": {
            "model": cpu_model(),
            "features": cpu_features(),
            "allowed_cpus": cpus,
            "available_threads": len(cpus),
            "physical_cores": physical_core_count(cpus),
            "lscpu": command_output(["lscpu", "-J"]) if shutil.which("lscpu") else "",
        },
        "compiler": compiler_metadata(actoralign),
        "tools": tools,
    }
    identity = {
        "system": {
            key: metadata["system"][key]
            for key in ("platform", "kernel", "architecture", "python", "container", "memory")
        },
        "cpu": {
            key: metadata["cpu"][key]
            for key in ("model", "features", "allowed_cpus", "available_threads", "physical_cores")
        },
        "compiler": metadata["compiler"],
    }
    metadata["identity"] = sha256_bytes(json.dumps(identity, sort_keys=True).encode())[:20]
    return metadata


def load_config(path):
    content = path.read_bytes()
    config = tomllib.loads(content.decode())
    unknown = set(config) - {"main", "alts"}
    if unknown:
        raise ValueError("unknown top-level config fields: " + ", ".join(sorted(unknown)))
    entries = config.get("main", [])
    if not entries:
        raise ValueError("the config must contain at least one [[main]] input")
    names = set()
    allowed_main = {"name", "fasta", "batch_size", "threads"}
    for entry in entries:
        unknown = set(entry) - allowed_main
        if unknown:
            raise ValueError(f"unknown fields in [[main]]: {', '.join(sorted(unknown))}")
        missing = allowed_main - set(entry)
        if missing:
            raise ValueError(f"missing fields in [[main]]: {', '.join(sorted(missing))}")
        if entry["name"] in names:
            raise ValueError(f"duplicate main input name: {entry['name']}")
        names.add(entry["name"])
        if not isinstance(entry["batch_size"], int) or entry["batch_size"] < 0:
            raise ValueError(f"invalid batch size for {entry['name']}")
        if not isinstance(entry["threads"], list) or not entry["threads"]:
            raise ValueError(f"threads for {entry['name']} must be a non-empty list")
        fasta = (ROOT / entry["fasta"]).resolve()
        if not fasta.is_file():
            raise ValueError(f"missing FASTA for {entry['name']}: {fasta}")
        entry["fasta"] = fasta
    alts = config.get("alts", {})
    unknown = set(alts) - {"inputs", "threads", "tools"}
    if unknown:
        raise ValueError("unknown fields in [alts]: " + ", ".join(sorted(unknown)))
    for name in alts.get("inputs", []):
        if name not in names:
            raise ValueError(f"unknown [alts] input: {name}")
    for tool in alts.get("tools", []):
        if tool not in TOOLS:
            raise ValueError(f"unknown alternative tool: {tool}")
    config["results"] = RESULTS
    return config, content


def resolve_threads(values, maximum, context, warnings):
    result = []
    for value in values:
        if value == "max":
            thread = maximum
        elif isinstance(value, int) and value > 0:
            thread = value
        else:
            raise ValueError(f"invalid thread count {value!r} for {context}")
        if thread > maximum:
            warnings.add(f"{context}: skipping {thread} threads; only {maximum} CPUs are available")
            continue
        result.append(thread)
    result = sorted(set(result), reverse=True)
    if not result:
        raise ValueError(f"no usable thread counts for {context}")
    return result


FASTA_CACHE = {}
FILE_HASH_CACHE = {}


def fasta_metadata(path):
    path = path.resolve()
    if path in FASTA_CACHE:
        return FASTA_CACHE[path]
    digest = hashlib.sha256()
    lengths = []
    length = None
    with path.open("rb") as source:
        for line in source:
            digest.update(line)
            if line.startswith(b">"):
                if length is not None:
                    lengths.append(length)
                length = 0
            elif length is not None:
                length += sum(not chr(byte).isspace() for byte in line)
    if length is not None:
        lengths.append(length)
    if not lengths:
        raise ValueError(f"no FASTA records in {path}")
    result = {
        "path": str(path),
        "sha256": digest.hexdigest(),
        "records": len(lengths),
        "bases": sum(lengths),
        "minimum_length": min(lengths),
        "maximum_length": max(lengths),
    }
    FASTA_CACHE[path] = result
    return result


def actoralign_command(paths, query, target, threads, batch_size, kernel="automatic", score_only=False):
    command = [
        str(paths["actoralign"]),
        "--query",
        str(query),
        "--target",
        str(target),
        "--output",
        NULL_OUTPUT,
        "--output-format",
        "paf",
        "--threads",
        str(threads),
        "--max-batch-size",
        str(batch_size),
        "--kernel",
        kernel,
    ]
    if score_only:
        command.extend(("--score-threshold", str(2**31 - 1)))
    return command


def make_run(suites, dataset, tool, threads, batch_size, command, result_path, kernel="automatic", preparations=None):
    query = fasta_metadata(dataset["query"])
    target = fasta_metadata(dataset["target"])
    return {
        "suites": sorted(set(suites)),
        "dataset": dataset["name"],
        "query": query,
        "target": target,
        "tool": tool,
        "kernel": kernel,
        "threads": threads,
        "batch_size": batch_size,
        "pairs": query["records"] * target["records"],
        "cells": query["bases"] * target["bases"],
        "command": command,
        "result_path": result_path,
        "preparations": preparations or [],
        "internal_metrics": tool == "actoralign",
    }


def preparation_for_blast(paths, results, dataset):
    metadata = fasta_metadata(dataset["target"])
    directory = results / "prepared" / metadata["sha256"][:16]
    prefix = directory / "blastdb"
    command = [
        str(paths["makeblastdb"]),
        "-in",
        str(dataset["target"]),
        "-dbtype",
        "nucl",
        "-out",
        str(prefix),
        "-parse_seqids",
        "-blastdb_version",
        "4",
    ]
    return {"name": "blast-database", "directory": directory, "command": command}, prefix


def alternative_command(tool, paths, dataset, threads, output, results):
    query = str(dataset["query"])
    target = str(dataset["target"])
    if tool == "sw-actors":
        return [
            str(paths[tool]),
            "-Q",
            query,
            "-S",
            target,
            "-O",
            output,
            "-A",
            str(threads),
            "-m",
            "2",
            "-M",
            "-1",
            "-g",
            "-2",
            "-R",
            "1",
            "-C",
            "1",
            f"--caf.scheduler.max-threads={threads}",
        ], []
    if tool == "parasail":
        return [
            str(paths[tool]),
            "-a",
            "sw_trace_scan_32",
            "-d",
            "-x",
            "-e",
            "2",
            "-o",
            "2",
            "-M",
            "2",
            "-X",
            "1",
            "-t",
            str(threads),
            "-f",
            target,
            "-q",
            query,
            "-g",
            output,
            "-O",
            "SAM",
        ], []
    if tool == "seqan":
        return [
            str(paths[tool]),
            "--query",
            query,
            "--target",
            target,
            "--output",
            output,
            "--threads",
            str(threads),
        ], []
    preparation, prefix = preparation_for_blast(paths, results, dataset)
    if tool == "swipe":
        command = [
            str(paths[tool]),
            "-p",
            "0",
            "-S",
            "1",
            "-i",
            query,
            "-d",
            str(prefix),
            "-r",
            "2",
            "-q",
            "-1",
            "-G",
            "0",
            "-E",
            "2",
            "-a",
            str(threads),
            "-v",
            str(fasta_metadata(dataset["target"])["records"]),
            "-b",
            str(fasta_metadata(dataset["target"])["records"]),
            "-e",
            "1e300",
            "-c",
            "0",
            "-o",
            output,
        ]
        return command, [preparation]
    if tool == "blast":
        command = [
            str(paths[tool]),
            "-query",
            query,
            "-db",
            str(prefix),
            "-out",
            output,
            "-num_threads",
            str(threads),
            "-task",
            "blastn",
            "-reward",
            "2",
            "-penalty",
            "-1",
            "-gapopen",
            "2",
            "-gapextend",
            "2",
            "-evalue",
            "1e300",
            "-max_target_seqs",
            str(fasta_metadata(dataset["target"])["records"]),
        ]
        return command, [preparation]
    raise ValueError(f"no adapter for {tool}")


def expand_runs(config, suite, paths):
    maximum = len(allowed_cpus())
    results = config["results"]
    warnings = set()
    main_by_name = {}
    runs = []
    selected = {"main", "kernel", "alts"} if suite == "all" else {suite}

    for entry in config["main"]:
        dataset = {"name": entry["name"], "query": entry["fasta"], "target": entry["fasta"]}
        main_by_name[entry["name"]] = (entry, dataset)
        if "main" not in selected:
            continue
        threads = resolve_threads(entry["threads"], maximum, entry["name"], warnings)
        for thread in threads:
            path = results / "main" / entry["name"] / f"batch-{entry['batch_size']}" / f"threads-{thread}" / "result.json"
            runs.append(
                make_run(
                    ["main"],
                    dataset,
                    "actoralign",
                    thread,
                    entry["batch_size"],
                    actoralign_command(paths, entry["fasta"], entry["fasta"], thread, entry["batch_size"]),
                    path,
                )
            )

    if "kernel" in selected:
        manifest = json.loads((KERNEL_DATA / "manifest.json").read_text())
        for case in manifest["cases"]:
            dataset = {
                "name": case["name"],
                "query": KERNEL_DATA / case["query"],
                "target": KERNEL_DATA / case["target"],
            }
            for batch_size in case["batch_sizes"]:
                for kernel in KERNELS:
                    path = results / "kernel" / case["name"] / kernel / f"batch-{batch_size}" / "result.json"
                    runs.append(
                        make_run(
                            ["kernel"],
                            dataset,
                            "actoralign",
                            1,
                            batch_size,
                            actoralign_command(
                                paths,
                                dataset["query"],
                                dataset["target"],
                                1,
                                batch_size,
                                kernel=kernel,
                                score_only=True,
                            ),
                            path,
                            kernel=kernel,
                        )
                    )

    if "alts" in selected:
        alts = config.get("alts", {})
        threads = resolve_threads(alts.get("threads", [1, "max"]), maximum, "alts", warnings)
        for input_name in alts.get("inputs", []):
            entry, dataset = main_by_name[input_name]
            for thread in threads:
                for tool in alts.get("tools", []):
                    if tool == "actoralign":
                        path = results / "main" / input_name / f"batch-{entry['batch_size']}" / f"threads-{thread}" / "result.json"
                        command = actoralign_command(
                            paths, dataset["query"], dataset["target"], thread, entry["batch_size"]
                        )
                        preparations = []
                    else:
                        path = results / "alts" / input_name / tool / f"threads-{thread}" / "result.json"
                        command, preparations = alternative_command(
                            tool, paths, dataset, thread, NULL_OUTPUT, results
                        )
                    runs.append(
                        make_run(
                            ["alts"],
                            dataset,
                            tool,
                            thread,
                            entry["batch_size"],
                            command,
                            path,
                            preparations=preparations,
                        )
                    )

    deduplicated = {}
    for run in runs:
        key = str(run["result_path"])
        if key in deduplicated:
            deduplicated[key]["suites"] = sorted(set(deduplicated[key]["suites"] + run["suites"]))
        else:
            deduplicated[key] = run
    return list(deduplicated.values()), sorted(warnings)


def executable_available(command):
    path = pathlib.Path(command[0])
    return path.is_file() and os.access(path, os.X_OK)


def run_label(run):
    suite = "+".join(run["suites"])
    detail = run["kernel"] if "kernel" in run["suites"] else run["tool"]
    return f"{suite}/{run['dataset']}/{detail}/t{run['threads']}/b{run['batch_size']}"


def run_spec(run, metadata):
    executable = pathlib.Path(run["command"][0])
    binary_hash = None
    if executable.is_file():
        if executable not in FILE_HASH_CACHE:
            FILE_HASH_CACHE[executable] = sha256_file(executable)
        binary_hash = FILE_HASH_CACHE[executable]
    return {
        "schema": 1,
        "machine": metadata["identity"],
        "query_sha256": run["query"]["sha256"],
        "target_sha256": run["target"]["sha256"],
        "tool": run["tool"],
        "kernel": run["kernel"],
        "threads": run["threads"],
        "batch_size": run["batch_size"],
        "command": run["command"],
        "binary_sha256": binary_hash,
    }


def read_result(path):
    try:
        return json.loads(path.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def run_state(run, metadata):
    result = read_result(run["result_path"])
    if not result:
        return "pending", None
    if result.get("spec") == run_spec(run, metadata):
        if result.get("status") == "ok":
            return "complete", result
        if result.get("status") == "failed":
            return "failed", result
    return "stale", result


def all_results(results):
    found = []
    if not results.exists():
        return found
    for path in results.rglob("result.json"):
        result = read_result(path)
        if result and "spec" in result:
            found.append(result)
    return found


def estimate_run(run, history):
    if run["cells"] <= 0:
        return None, "unknown"
    candidates = []
    for result in history:
        if result.get("status") != "ok" or result.get("tool") != run["tool"]:
            continue
        if result.get("kernel") != run["kernel"] or not result.get("cells") or not result.get("wall_ns"):
            continue
        per_thread_rate = result["cells"] / result["wall_ns"] / max(1, result.get("threads", 1))
        same_dataset = result.get("dataset") == run["dataset"]
        candidates.append((same_dataset, per_thread_rate))
    if candidates:
        preferred = [rate for same, rate in candidates if same] or [rate for _, rate in candidates]
        rate = statistics.median(preferred) * run["threads"]
        return round(run["cells"] / rate), "measured"
    fallback = {
        "scalar": 0.5,
        "striped": 4.0,
        "scan": 4.0,
        "antidiagonal": 3.0,
        "interseq": 5.0,
        "automatic": 3.0,
    }.get(run["kernel"], 1.0)
    return round(run["cells"] / (fallback * run["threads"])), "rough"


def format_duration(nanoseconds):
    if nanoseconds is None:
        return "?"
    seconds = max(0, nanoseconds / 1e9)
    if seconds < 60:
        return f"{seconds:.1f}s"
    minutes = int(seconds // 60)
    seconds = int(seconds % 60)
    if minutes < 60:
        return f"{minutes}m{seconds:02d}s"
    hours = minutes // 60
    minutes %= 60
    if hours < 48:
        return f"{hours}h{minutes:02d}m"
    days = hours // 24
    hours %= 24
    return f"{days}d{hours:02d}h"


def format_bytes(value):
    if value is None:
        return "?"
    number = float(value)
    for suffix in ("B", "KiB", "MiB", "GiB", "TiB"):
        if number < 1024 or suffix == "TiB":
            return f"{number:.1f}{suffix}"
        number /= 1024


def print_plan(runs, metadata, history):
    rows = []
    total = 0
    unknown = False
    for run in runs:
        state, result = run_state(run, metadata)
        estimate, confidence = estimate_run(run, history)
        if state == "complete":
            estimate = result.get("wall_ns", estimate)
        elif estimate is None:
            unknown = True
        else:
            total += estimate
        available = executable_available(run["command"])
        if run["preparations"] and not pathlib.Path(run["preparations"][0]["command"][0]).is_file():
            available = False
        rows.append((state, available, format_duration(estimate), confidence, run_label(run)))
    print(f"machine: {metadata['cpu']['model']}")
    print(
        f"threads: {metadata['cpu']['available_threads']} available, "
        f"{metadata['cpu']['physical_cores'] or '?'} physical"
    )
    compiler = metadata["compiler"]["version"].splitlines()
    print(f"compiler: {compiler[0] if compiler else 'unknown'}")
    print()
    for state, available, estimate, confidence, label in rows:
        marker = "ok" if available else "MISSING"
        print(f"{state:8} {marker:7} {estimate:>9} {confidence:8}  {label}")
    pending = sum(state != "complete" for state, _, _, _, _ in rows)
    suffix = "+ unknown runs" if unknown else ""
    print(f"\n{len(rows)} runs, {pending} pending; estimated pending time {format_duration(total)} {suffix}".rstrip())


def filter_runs(runs, patterns):
    if not patterns:
        return runs
    return [run for run in runs if any(pattern.lower() in run_label(run).lower() for pattern in patterns)]


def live_process(pid):
    if platform.system() == "Linux":
        pids = [pid]
        seen = set()
        for current in pids:
            if current in seen:
                continue
            seen.add(current)
            children = pathlib.Path(f"/proc/{current}/task/{current}/children")
            try:
                pids.extend(int(value) for value in children.read_text().split())
            except OSError:
                pass
        rss = 0
        cpu_seconds = 0.0
        ticks = os.sysconf("SC_CLK_TCK")
        for current in seen:
            try:
                status = pathlib.Path(f"/proc/{current}/status").read_text()
                for line in status.splitlines():
                    if line.startswith("VmRSS:"):
                        rss += int(line.split()[1]) * 1024
                        break
                stat = pathlib.Path(f"/proc/{current}/stat").read_text()
                fields = stat[stat.rfind(")") + 2 :].split()
                cpu_seconds += (int(fields[11]) + int(fields[12])) / ticks
            except (OSError, ValueError, IndexError):
                pass
        return {"rss_bytes": rss, "cpu_seconds": cpu_seconds}
    if platform.system() == "Darwin":
        output = command_output(["ps", "-o", "rss=,%cpu=", "-p", str(pid)], timeout=2)
        fields = output.split()
        if len(fields) >= 2:
            try:
                return {"rss_bytes": int(fields[0]) * 1024, "cpu_percent": float(fields[1])}
            except ValueError:
                pass
    return {"rss_bytes": None}


def render_progress(index, total, run, elapsed_ns, estimate_ns, remaining_ns, live, cpu_cores):
    if estimate_ns:
        fraction = min(0.99, elapsed_ns / estimate_ns)
        current_remaining = max(0, estimate_ns - elapsed_ns)
    else:
        fraction = 0
        current_remaining = None
    width = 18
    filled = min(width, int(width * fraction))
    bar = "#" * filled + "-" * (width - filled)
    eta = current_remaining + remaining_ns if current_remaining is not None else None
    cpu = f"{cpu_cores:.1f} cores" if cpu_cores is not None else "CPU ?"
    return (
        f"[{index}/{total}] [{bar}] {fraction * 100:5.1f}% {run_label(run)} | "
        f"elapsed {format_duration(elapsed_ns)} | suite ETA {format_duration(eta)} | "
        f"{cpu} | RSS {format_bytes(live.get('rss_bytes'))}"
    )


def usage_values(usage, sampled_peak):
    if usage is None:
        return {}
    peak = int(usage.ru_maxrss if sys.platform == "darwin" else usage.ru_maxrss * 1024)
    return {
        "user_cpu_ns": round(usage.ru_utime * 1e9),
        "system_cpu_ns": round(usage.ru_stime * 1e9),
        "peak_rss_bytes": max(peak, sampled_peak),
        "minor_page_faults": usage.ru_minflt,
        "major_page_faults": usage.ru_majflt,
        "voluntary_context_switches": usage.ru_nvcsw,
        "involuntary_context_switches": usage.ru_nivcsw,
        "input_blocks": usage.ru_inblock,
        "output_blocks": usage.ru_oublock,
    }


def derived_values(internal, wall_ns, usage):
    metrics = internal.get("metrics", {})
    kernel = metrics.get("kernel", {})
    traceback = metrics.get("traceback", {})
    actor_compute = metrics.get("actor_compute", {})
    actor_coordinator = metrics.get("actor_coordinator", {})
    actor_output = metrics.get("actor_output", {})
    cells = kernel.get("work", 0)
    computation_ns = kernel.get("inclusive_ns", 0) + traceback.get("inclusive_ns", 0)
    actor_ns = (
        actor_compute.get("self_ns", 0)
        + actor_coordinator.get("inclusive_ns", 0)
        + actor_output.get("self_ns", 0)
    )
    cpu_ns = usage.get("user_cpu_ns", 0) + usage.get("system_cpu_ns", 0)
    return {
        "instrumented_cells": cells,
        "wall_gcups": cells / wall_ns if cells and wall_ns else 0,
        "kernel_gcups_per_worker_time": cells / kernel["inclusive_ns"]
        if cells and kernel.get("inclusive_ns")
        else 0,
        "actor_ns": actor_ns,
        "computation_ns": computation_ns,
        "actor_computation_ratio": actor_ns / computation_ns if computation_ns else 0,
        "actor_kernel_ratio": actor_ns / kernel["inclusive_ns"]
        if kernel.get("inclusive_ns")
        else 0,
        "average_cpu_parallelism": cpu_ns / wall_ns if wall_ns else 0,
    }


def wait_process(process, index, total, run, estimate_ns, remaining_ns, started_ns):
    terminal = sys.stdout.isatty()
    interval = 0.5 if terminal else 30.0
    next_update = time.monotonic() + interval
    previous_cpu = None
    previous_time = None
    sampled_peak = 0
    usage = None
    while True:
        try:
            waited, status, usage = os.wait4(process.pid, os.WNOHANG)
        except AttributeError:
            waited = 0
            status = 0
            if process.poll() is not None:
                waited = process.pid
        if waited:
            if hasattr(os, "waitstatus_to_exitcode"):
                process.returncode = os.waitstatus_to_exitcode(status)
            break
        now = time.monotonic()
        if now >= next_update:
            live = live_process(process.pid)
            sampled_peak = max(sampled_peak, live.get("rss_bytes") or 0)
            cpu_cores = None
            if "cpu_percent" in live:
                cpu_cores = live["cpu_percent"] / 100
            elif "cpu_seconds" in live and previous_cpu is not None:
                cpu_cores = (live["cpu_seconds"] - previous_cpu) / (now - previous_time)
            previous_cpu = live.get("cpu_seconds")
            previous_time = now
            elapsed = time.perf_counter_ns() - started_ns
            line = render_progress(index, total, run, elapsed, estimate_ns, remaining_ns, live, cpu_cores)
            if terminal:
                print("\r" + line + "\x1b[K", end="", flush=True)
            else:
                print(line, flush=True)
            next_update = now + interval
        time.sleep(0.05)
    if terminal:
        print("\r\x1b[K", end="", flush=True)
    return usage, sampled_peak


def ensure_prepared(preparation):
    directory = preparation["directory"]
    marker = directory / "prepared.json"
    executable = pathlib.Path(preparation["command"][0])
    if not executable.is_file():
        raise RuntimeError(f"missing preparation tool: {executable}")
    spec = {
        "command": preparation["command"],
        "executable_sha256": sha256_file(executable),
    }
    existing = read_result(marker)
    if existing and all(existing.get(key) == value for key, value in spec.items()):
        if any(directory.glob("blastdb.*")):
            return
    directory.mkdir(parents=True, exist_ok=True)
    log = directory / "prepare.log"
    started = time.perf_counter_ns()
    with log.open("wb") as output:
        completed = subprocess.run(preparation["command"], stdout=output, stderr=subprocess.STDOUT)
    if completed.returncode != 0:
        raise RuntimeError(f"preparation failed; see {log}")
    spec["wall_ns"] = time.perf_counter_ns() - started
    write_json(marker, spec)


def execute_run(run, metadata, estimate_ns, remaining_ns, index, total, force):
    state, result = run_state(run, metadata)
    if state == "complete" and not force:
        suites = sorted(set(result.get("suites", []) + run["suites"]))
        if suites != result.get("suites"):
            result["suites"] = suites
            write_json(run["result_path"], result)
        return result, "skipped"
    if state == "stale" and not force:
        raise RuntimeError(f"stale result at {run['result_path']}; pass --force to replace it")
    if not executable_available(run["command"]):
        raise RuntimeError(f"missing executable: {run['command'][0]}")
    for preparation in run["preparations"]:
        ensure_prepared(preparation)

    directory = run["result_path"].parent
    directory.mkdir(parents=True, exist_ok=True)
    metrics_path = directory / "metrics.json"
    metrics_path.unlink(missing_ok=True)
    environment = os.environ.copy()
    if run["internal_metrics"]:
        environment["ACTORALIGN_METRICS"] = str(metrics_path)
    else:
        environment.pop("ACTORALIGN_METRICS", None)
    started_at = datetime.datetime.now(datetime.timezone.utc).isoformat()
    started_ns = time.perf_counter_ns()
    with (directory / "stdout.log").open("wb") as stdout, (directory / "stderr.log").open(
        "wb"
    ) as stderr:
        process = subprocess.Popen(run["command"], env=environment, stdout=stdout, stderr=stderr)
        try:
            usage, sampled_peak = wait_process(
                process, index, total, run, estimate_ns, remaining_ns, started_ns
            )
        except KeyboardInterrupt:
            process.terminate()
            try:
                os.wait4(process.pid, 0)
            except (AttributeError, ChildProcessError):
                process.wait()
            raise
    wall_ns = time.perf_counter_ns() - started_ns
    usage = usage_values(usage, sampled_peak)
    internal_available = True
    try:
        internal = json.loads(metrics_path.read_text())
    except (OSError, json.JSONDecodeError):
        internal_available = False
        internal = {"metrics": {}, "counters": {}}
    measurement_ok = process.returncode == 0 and (
        not run["internal_metrics"] or internal_available
    )
    result = {
        "schema": 1,
        "status": "ok" if measurement_ok else "failed",
        "exit_code": process.returncode,
        "started_at": started_at,
        "suites": run["suites"],
        "dataset": run["dataset"],
        "tool": run["tool"],
        "kernel": run["kernel"],
        "threads": run["threads"],
        "batch_size": run["batch_size"],
        "pairs": run["pairs"],
        "cells": run["cells"],
        "command": run["command"],
        "query": run["query"],
        "target": run["target"],
        "wall_ns": wall_ns,
        **usage,
        "internal_metrics": internal_available and run["internal_metrics"],
        "metrics": internal.get("metrics", {}),
        "counters": internal.get("counters", {}),
        "derived": derived_values(internal, wall_ns, usage),
        "machine": {
            "identity": metadata["identity"],
            "cpu": metadata["cpu"]["model"],
            "available_threads": metadata["cpu"]["available_threads"],
            "compiler": metadata["compiler"]["version"].splitlines()[0]
            if metadata["compiler"]["version"]
            else "unknown",
        },
        "spec": run_spec(run, metadata),
    }
    result["derived"]["workload_gcups"] = run["cells"] / wall_ns if wall_ns else 0
    write_json(run["result_path"], result)
    gcups = run["cells"] / wall_ns if wall_ns else 0
    print(
        f"[{index}/{total}] {result['status']:6} {run_label(run)} in {format_duration(wall_ns)} "
        f"({gcups:.3f} GCUPS, peak {format_bytes(usage.get('peak_rss_bytes'))})"
    )
    if process.returncode != 0:
        raise RuntimeError(f"benchmark failed; see {directory / 'stderr.log'}")
    if run["internal_metrics"] and not internal_available:
        raise RuntimeError(f"ActorAlign did not produce {metrics_path}")
    return result, "ran"


def flatten_result(result, path):
    row = {
        "run": str(path.parent),
        "suites": ",".join(result.get("suites", [])),
        "dataset": result.get("dataset"),
        "tool": result.get("tool"),
        "kernel": result.get("kernel"),
        "threads": result.get("threads"),
        "batch_size": result.get("batch_size"),
        "pairs": result.get("pairs"),
        "cells": result.get("cells"),
        "wall_ns": result.get("wall_ns"),
        "status": result.get("status"),
        "exit_code": result.get("exit_code"),
        "internal_metrics": result.get("internal_metrics"),
        "command": " ".join(result.get("command", [])),
    }
    for field in (
        "user_cpu_ns",
        "system_cpu_ns",
        "peak_rss_bytes",
        "minor_page_faults",
        "major_page_faults",
        "voluntary_context_switches",
        "involuntary_context_switches",
        "input_blocks",
        "output_blocks",
    ):
        row[field] = result.get(field)
    for group in ("counters", "derived", "machine"):
        for key, value in result.get(group, {}).items():
            row[f"{group}.{key}"] = value
    for metric, values in result.get("metrics", {}).items():
        for key, value in values.items():
            row[f"metric.{metric}.{key}"] = value
    return row


def write_csv(path, rows):
    fields = sorted({field for row in rows for field in row})
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fields)
        writer.writeheader()
        writer.writerows(rows)


def export_results(results):
    grouped = {}
    rows = []
    for path in sorted(results.rglob("result.json")):
        result = read_result(path)
        if not result or "spec" not in result:
            continue
        row = flatten_result(result, path)
        rows.append(row)
        grouped.setdefault(result.get("dataset", "unknown"), []).append(row)
    if not rows:
        raise RuntimeError(f"no completed benchmark results beneath {results}")
    csv_directory = results / "csv"
    write_csv(csv_directory / "all.csv", rows)
    for dataset, dataset_rows in grouped.items():
        write_csv(csv_directory / f"{dataset}.csv", dataset_rows)
    print(f"exported {len(rows)} results to {csv_directory}")


def main():
    parser = argparse.ArgumentParser(description="ActorAlign paper benchmark suite")
    parser.add_argument("--config", type=pathlib.Path, default=DEFAULT_CONFIG)
    subparsers = parser.add_subparsers(dest="action", required=True)
    for action in ("plan", "run"):
        command = subparsers.add_parser(action)
        command.add_argument("suite", choices=("all", "main", "kernel", "alts"), nargs="?", default="all")
        command.add_argument("--only", action="append", default=[], metavar="TEXT")
        if action == "run":
            command.add_argument("--force", action="store_true")
    subparsers.add_parser("export")
    arguments = parser.parse_args()

    config_path = arguments.config.resolve()
    try:
        config, config_bytes = load_config(config_path)
        paths = tool_paths()
        metadata = machine_metadata(config_path, config_bytes, paths)
        config["results"].mkdir(parents=True, exist_ok=True)
        write_json(config["results"] / "metadata.json", metadata)
        if arguments.action == "export":
            export_results(config["results"])
            return
        runs, warnings = expand_runs(config, arguments.suite, paths)
        for warning in warnings:
            print(f"warning: {warning}", file=sys.stderr)
        runs = filter_runs(runs, arguments.only)
        if not runs:
            raise ValueError("no benchmarks matched")
        history = all_results(config["results"])
        if arguments.action == "plan":
            print_plan(runs, metadata, history)
            return

        pending = []
        for run in runs:
            state, result = run_state(run, metadata)
            estimate, confidence = estimate_run(run, history)
            pending.append({"run": run, "state": state, "estimate": estimate, "confidence": confidence})
        total = len(pending)
        for index, item in enumerate(pending, 1):
            run = item["run"]
            future = sum(
                entry["estimate"] or 0
                for entry in pending[index:]
                if arguments.force or entry["state"] != "complete"
            )
            result, action = execute_run(
                run,
                metadata,
                item["estimate"],
                future,
                index,
                total,
                arguments.force,
            )
            if action == "skipped":
                print(f"[{index}/{total}] skip   {run_label(run)}")
            elif result:
                history.append(result)
                for future_item in pending[index:]:
                    future_item["estimate"], future_item["confidence"] = estimate_run(
                        future_item["run"], history
                    )
        export_results(config["results"])
    except (OSError, ValueError, RuntimeError) as error:
        parser.error(str(error))


if __name__ == "__main__":
    main()
