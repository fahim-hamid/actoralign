#!/usr/bin/env python3
"""Generate the deterministic synthetic inputs of the benchmark suite."""

import argparse
import hashlib
import json
import math
import pathlib
import random

ROOT = pathlib.Path(__file__).resolve().parent
DATASET = ROOT.parent
LINE_WIDTH = 80

UNIFORM = {"tiny_many": 128, "short_many": 256, "medium_uniform": 1024, "uniform_2048": 2048,
           "uniform_4096": 4096, "long_uniform": 8192}
IDENTITIES = (50, 80, 95, 99)

CASES = [{"name": name, "description": f"uniform {length} nt self-product",
          "query": [length] * (65536 // length)} for name, length in UNIFORM.items()]
CASES += [
    {"name": "skewed_lengths", "description": "log-uniform lengths 128 to 8192 nt",
     "query": [round(128 * math.pow(64, index / 63)) for index in range(64)]},
    {"name": "query_short", "description": "short queries against long targets",
     "query": [256] * 64, "target": [4096] * 64},
    {"name": "query_long", "description": "long queries against short targets",
     "query": [4096] * 64, "target": [256] * 64},
    {"name": "occupancy", "description": "2048 nt pairs for interseq batch limits 1 to 16",
     "query": [2048] * 16},
]
CASES += [{"name": f"identity_{identity}", "identity": identity / 100,
           "description": f"one 8192 nt query against 32 copies at {identity} % identity",
           "query": [8192], "target": [8192] * 32} for identity in IDENTITIES]

READS = (
    {"name": "reads_short", "source": "human/human_genes_500_5000.fasta", "count": 4000,
     "length": (150, 150), "error": 0.01, "description": "150 nt reads with 1 % substitutions"},
    {"name": "reads_long", "source": "human/human_genes_10000_30000.fasta", "count": 400,
     "length": (5000, 20000), "error": 0.05,
     "description": "5 to 20 knt reads with 5 % errors (3 % substitutions, 1 % insertions, 1 % deletions)"},
)


def seed_for(name, role):
    digest = hashlib.sha256(f"actoralign-kernel-v2:{name}:{role}".encode()).digest()
    return int.from_bytes(digest[:8], "little")


def random_sequence(rng, length):
    return "".join(rng.choice("ACGT") for _ in range(length))


def mutate(rng, bases, substitution, insertion, deletion):
    result = []
    for base in bases:
        draw = rng.random()
        if draw < deletion:
            continue
        if draw < deletion + insertion:
            result.append(rng.choice("ACGT"))
        result.append(rng.choice("ACGT".replace(base, "") or "ACGT") if draw < deletion + insertion + substitution else base)
    return "".join(result)


def fasta_text(name, records):
    lines = []
    for index, (bases, note) in enumerate(records, 1):
        lines.append(f">{name}_{index:04d}|length={len(bases)}{note}")
        lines.extend(bases[offset:offset + LINE_WIDTH] for offset in range(0, len(bases), LINE_WIDTH))
    return ("\n".join(lines) + "\n").encode()


def read_fasta(path):
    sequences, current = [], []
    for line in path.read_text().splitlines():
        if line.startswith(">"):
            if current:
                sequences.append("".join(current))
            current = []
        else:
            current.append(line.strip().upper())
    if current:
        sequences.append("".join(current))
    return sequences


def synthetic_files():
    files, manifest = {}, []
    for case in CASES:
        name = case["name"]
        rng = random.Random(seed_for(name, "query"))
        queries = [(random_sequence(rng, length), "") for length in case["query"]]
        if "identity" in case:
            divergence = 1 - case["identity"]
            rng = random.Random(seed_for(name, "target"))
            targets = [(mutate(rng, queries[0][0], divergence * 0.7, divergence * 0.15, divergence * 0.15),
                        f"|identity={case['identity']}") for _ in case["target"]]
        elif "target" in case:
            rng = random.Random(seed_for(name, "target"))
            targets = [(random_sequence(rng, length), "") for length in case["target"]]
        else:
            targets = None
        query_file = f"{name}_query.fasta" if targets else f"{name}.fasta"
        files[query_file] = fasta_text(f"{name}_query" if targets else name, queries)
        target_file = query_file
        if targets:
            target_file = f"{name}_target.fasta"
            files[target_file] = fasta_text(f"{name}_target", targets)
        query_bases = sum(len(bases) for bases, _ in queries)
        target_bases = sum(len(bases) for bases, _ in targets) if targets else query_bases
        manifest.append({"name": name, "description": case["description"], "query": query_file,
                         "target": target_file, "queries": len(queries),
                         "targets": len(targets) if targets else len(queries),
                         "cells": query_bases * target_bases})
    files["manifest.json"] = (json.dumps({"generator": "actoralign-kernel-v2", "cases": manifest}, indent=2) + "\n").encode()
    return files


def read_files():
    files = {}
    for case in READS:
        genes = read_fasta(DATASET / case["source"])
        rng = random.Random(seed_for(case["name"], "reads"))
        low, high = case["length"]
        error = case["error"]
        substitution, indel = (error, 0.0) if low == high else (error * 0.6, error * 0.2)
        records = []
        for _ in range(case["count"]):
            gene = rng.randrange(len(genes))
            length = min(rng.randint(low, high), len(genes[gene]))
            start = rng.randrange(len(genes[gene]) - length + 1)
            bases = mutate(rng, genes[gene][start:start + length], substitution, indel, indel)
            records.append((bases, f"|gene={gene}|start={start}"))
        files[f"{case['name']}.fasta"] = fasta_text(case["name"], records)
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify committed files")
    arguments = parser.parse_args()
    outputs = [(ROOT, synthetic_files()), (DATASET / "reads", read_files())]
    stale = []
    for directory, files in outputs:
        directory.mkdir(exist_ok=True)
        for name, content in files.items():
            path = directory / name
            if arguments.check:
                if not path.exists() or path.read_bytes() != content:
                    stale.append(str(path.relative_to(DATASET.parent)))
            else:
                path.write_bytes(content)
                print(f"generated {path.relative_to(DATASET.parent)} ({len(content)} bytes)")
    if stale:
        parser.error("out-of-date generated files: " + ", ".join(stale))


if __name__ == "__main__":
    main()
