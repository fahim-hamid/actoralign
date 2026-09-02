#!/usr/bin/env python3

import argparse
import hashlib
import json
import math
import pathlib
import random


ROOT = pathlib.Path(__file__).resolve().parent
LINE_WIDTH = 80
IUPAC = "MRWSYKVHDBN"


CASES = (
    {
        "name": "short_many",
        "description": "many short, uniformly sized sequences",
        "query": (256, [256] * 256),
    },
    {
        "name": "medium_uniform",
        "description": "uniform medium-length sequences",
        "query": (64, [1024] * 64),
    },
    {
        "name": "long_uniform",
        "description": "few long sequences",
        "query": (8, [8192] * 8),
    },
    {
        "name": "skewed_lengths",
        "description": "log-uniform sequence lengths that stress SIMD lane utilisation",
        "query": (
            64,
            [round(128 * math.pow(64, index / 63)) for index in range(64)],
        ),
    },
    {
        "name": "iupac_dense",
        "description": "medium sequences with dense ambiguous IUPAC bases",
        "query": (64, [1024] * 64),
        "ambiguous_fraction": 0.25,
    },
    {
        "name": "query_short",
        "description": "short queries against long targets",
        "query": (64, [256] * 64),
        "target": (64, [4096] * 64),
    },
    {
        "name": "query_long",
        "description": "long queries against short targets",
        "query": (64, [4096] * 64),
        "target": (64, [256] * 64),
    },
)


def seed_for(name, role):
    digest = hashlib.sha256(f"actoralign-kernel-v1:{name}:{role}".encode()).digest()
    return int.from_bytes(digest[:8], "little")


def sequence(rng, length, ambiguous_fraction):
    result = []
    for _ in range(length):
        if rng.random() < ambiguous_fraction:
            result.append(rng.choice(IUPAC))
        else:
            result.append(rng.choice("ACGT"))
    return "".join(result)


def fasta_bytes(name, role, lengths, ambiguous_fraction):
    rng = random.Random(seed_for(name, role))
    lines = []
    for index, length in enumerate(lengths, 1):
        lines.append(f">{name}_{role}_{index:04d}|length={length}")
        bases = sequence(rng, length, ambiguous_fraction)
        lines.extend(bases[offset : offset + LINE_WIDTH] for offset in range(0, length, LINE_WIDTH))
    return ("\n".join(lines) + "\n").encode()


def generate():
    files = {}
    manifest_cases = []
    for case in CASES:
        name = case["name"]
        ambiguous_fraction = case.get("ambiguous_fraction", 0.02)
        query_lengths = case["query"][1]
        target_lengths = case.get("target", case["query"])[1]
        split = "target" in case
        query_name = f"{name}_query.fasta" if split else f"{name}.fasta"
        files[query_name] = fasta_bytes(name, "query", query_lengths, ambiguous_fraction)
        target_name = query_name
        if split:
            target_name = f"{name}_target.fasta"
            files[target_name] = fasta_bytes(name, "target", target_lengths, ambiguous_fraction)
        manifest_cases.append(
            {
                "name": name,
                "description": case["description"],
                "query": query_name,
                "target": target_name,
                "queries": len(query_lengths),
                "targets": len(target_lengths),
                "query_bases": sum(query_lengths),
                "target_bases": sum(target_lengths),
                "cells": sum(query_lengths) * sum(target_lengths),
                "ambiguous_fraction": ambiguous_fraction,
                "batch_sizes": [1, 4, 8, 16, 32]
                if name == "medium_uniform"
                else [16],
            }
        )
    manifest = {"schema": 1, "generator": "actoralign-kernel-v1", "cases": manifest_cases}
    files["manifest.json"] = (json.dumps(manifest, indent=2) + "\n").encode()
    return files


def main():
    parser = argparse.ArgumentParser(description="Generate deterministic ActorAlign kernel inputs")
    parser.add_argument("--check", action="store_true", help="verify committed files")
    arguments = parser.parse_args()

    files = generate()
    mismatches = []
    for name, content in files.items():
        path = ROOT / name
        if arguments.check:
            if not path.exists() or path.read_bytes() != content:
                mismatches.append(name)
        else:
            path.write_bytes(content)
            print(f"generated {path.relative_to(ROOT.parent.parent)}")
    if mismatches:
        parser.error("out-of-date generated files: " + ", ".join(mismatches))


if __name__ == "__main__":
    main()
