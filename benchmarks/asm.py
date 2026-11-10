#!/usr/bin/env python3
"""Extract the hot inner loops of every SIMD kernel instantiation and model them with llvm-mca.

    asm.py --binary build-bench/actoralign-bench [--namespace N_AVX2] [--cpu znver3]

Writes benchmark-results/loops/<kernel>_<width>_<local|edge>_<gaps>[_N].s and loops.csv.
"""

import argparse
import csv
import pathlib
import re
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark-results"
FUNCTION = re.compile(r"^[0-9a-f]+ <(.*)>:$")
INSTRUCTION = re.compile(r"^\s*([0-9a-f]+):\s+(\S+)\s*(.*)$")
# The interseq row loops live in interseq_rows since the row-pair restructure.
KERNEL = re.compile(r"(N_\w+)::(?:kernel_|(?=interseq_rows<))(\w+?)(?:_rows)?<((?:unsigned )?(?:short|int)|signed char), (true|false)(?:, (\d+)ul)?>")
BRANCH_TARGET = re.compile(r"^(?:0x)?([0-9a-f]+)")
SHUFFLES = ("vperm", "vpalignr", "vpshuf", "vpunpck", "vinserti", "vextracti", "vpslldq", "vpsrldq", "vpbroadcast",
            "vpmovzx", "vpmovsx", "vpack", "vpblend", "vblend", "vpermq", "vshuf", "vpinsr", "vpextr")
FIELDS = ["binary", "namespace", "kernel", "width", "mode", "gaps", "rank", "function", "start", "end", "bytes",
          "instructions", "uops", "block_rthroughput", "ipc", "loads", "stores", "shuffles", "saturating", "maxmin",
          "compares", "spills", "vector_registers", "branches", "bottleneck_pressure_pct", "bottleneck_dependency_pct",
          "top_resource", "top_resource_pressure"]


def tool(name, override):
    if override:
        return override
    for candidate in (name, f"{name}-23", f"{name}-22", f"{name}-21"):
        if shutil.which(candidate):
            return candidate
    for prefix in ("/opt/homebrew/opt/llvm/bin", "/usr/local/opt/llvm/bin", "/usr/lib/llvm-23/bin"):
        if (pathlib.Path(prefix) / name).exists():
            return str(pathlib.Path(prefix) / name)
    sys.exit(f"{name} not found; pass --{name.split('-')[-1]}")


def disassemble(objdump, binary):
    text = subprocess.run([objdump, "-d", "--no-show-raw-insn", "-C", binary], capture_output=True, text=True, check=True).stdout
    functions, current = {}, None
    for line in text.splitlines():
        header = FUNCTION.match(line)
        if header:
            current = header.group(1)
            functions[current] = []
            continue
        instruction = INSTRUCTION.match(line)
        if instruction and current is not None:
            address, mnemonic, operands = instruction.groups()
            functions[current].append((int(address, 16), mnemonic, operands.split("#")[0].strip()))
    return functions


def leaf_loops(instructions):
    """Backward branches whose body contains no other backward branch, as (start, end) index pairs."""
    by_address = {address: index for index, (address, _, _) in enumerate(instructions)}
    loops = []
    for index, (address, mnemonic, operands) in enumerate(instructions):
        if not mnemonic.startswith("j"):
            continue
        match = BRANCH_TARGET.match(operands)
        if not match:
            continue
        target = int(match.group(1), 16)
        if target in by_address and target <= address:
            loops.append((by_address[target], index))
    leaves = []
    for start, end in loops:
        nested = any(start < s and e <= end and (s, e) != (start, end) for s, e in loops)
        if not nested:
            leaves.append((start, end))
    return leaves


DP_OP = re.compile(r"^vp(add|sub|max|min|cmp)[a-z]*[bwd]$")


def is_dp_op(mnemonic, operands):
    """Byte, word or dword add/sub/max/min/compare: what a DP recurrence is made of. Profile
    builds, copies and the autovectorised 64-bit length loops score zero."""
    vector = "ymm" in operands or "xmm" in operands or "zmm" in operands
    return vector and DP_OP.match(mnemonic) is not None


def classify(body):
    counts = {"loads": 0, "stores": 0, "shuffles": 0, "saturating": 0, "maxmin": 0, "compares": 0, "spills": 0, "branches": 0}
    registers = set()
    for _, mnemonic, operands in body:
        parts = [part.strip() for part in re.split(r",(?![^(]*\))", operands)] if operands else []
        memory = [part for part in parts if "(" in part]
        registers.update(re.findall(r"%([xyz]mm\d+)", operands))
        if mnemonic.startswith("j"):
            counts["branches"] += 1
            continue
        if memory:
            destination = parts[-1] if parts else ""
            if "(" in destination and not mnemonic.startswith(("cmp", "test", "vpcmp")):
                counts["stores"] += 1
            else:
                counts["loads"] += 1
            # Stack traffic only; rbp is an ordinary base register in these builds.
            if any("%rsp" in part for part in memory):
                counts["spills"] += 1
        if mnemonic.startswith(SHUFFLES):
            counts["shuffles"] += 1
        if mnemonic.startswith(("vpadds", "vpsubs", "vpaddus", "vpsubus")):
            counts["saturating"] += 1
        if mnemonic.startswith(("vpmax", "vpmin")):
            counts["maxmin"] += 1
        if mnemonic.startswith(("vpcmp", "vptest")):
            counts["compares"] += 1
    counts["vector_registers"] = len({r for r in registers})
    return counts


def mca_text(body):
    lines = []
    for _, mnemonic, operands in body:
        if mnemonic.startswith("j"):
            continue
        operands = re.sub(r"<[^>]*>", "", operands).strip()
        lines.append(f"\t{mnemonic}\t{operands}".rstrip())
    return "\n".join(lines) + "\n"


def run_mca(mca, cpu, triple, text):
    done = subprocess.run([mca, f"-mtriple={triple}", f"-mcpu={cpu}", "-iterations=200", "-bottleneck-analysis",
                           "-resource-pressure=true"], input=text, capture_output=True, text=True)
    out = done.stdout + done.stderr
    result = {"uops": "", "block_rthroughput": "", "ipc": "", "bottleneck_pressure_pct": "", "bottleneck_dependency_pct": "",
              "top_resource": "", "top_resource_pressure": ""}
    for key, pattern in (("uops", r"Total uOps:\s+(\d+)"), ("block_rthroughput", r"Block RThroughput:\s+([\d.]+)"),
                         ("ipc", r"\bIPC:\s+([\d.]+)"), ("bottleneck_pressure_pct", r"Resource Pressure\s+\[\s*([\d.]+)%"),
                         ("bottleneck_dependency_pct", r"Data Dependencies:\s+\[\s*([\d.]+)%")):
        match = re.search(pattern, out)
        if match:
            result[key] = match.group(1)
    iterations = re.search(r"Iterations:\s+(\d+)", out)
    if iterations and result["uops"]:
        result["uops"] = str(int(result["uops"]) // int(iterations.group(1)))
    names = re.findall(r"^\[(\d+(?:\.\d+)?)\]\s+-\s+(\S+)", out, re.MULTILINE)
    pressure = re.search(r"Resource pressure per iteration:\n(.*)\n(.*)\n", out)
    if names and pressure:
        values = pressure.group(2).split()
        pairs = [(name, float(v)) for (_, name), v in zip(names, values) if v != "-"]
        if pairs:
            top = max(pairs, key=lambda pair: pair[1])
            result["top_resource"], result["top_resource_pressure"] = top[0], f"{top[1]:.2f}"
    return result, out


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--binary", required=True, help="actoralign-bench, actoralign or a simd.cpp object file")
    parser.add_argument("--namespace", default="N_AVX2", help="Highway target namespace to extract")
    parser.add_argument("--cpu", default="znver3")
    parser.add_argument("--objdump", help="llvm-objdump path")
    parser.add_argument("--mca", help="llvm-mca path")
    parser.add_argument("--min-vector", type=int, default=4, help="DP arithmetic instructions a loop needs to be reported")
    parser.add_argument("--max-loops", type=int, default=3, help="loops reported per kernel instantiation")
    parser.add_argument("--triple", default="x86_64-unknown-linux-gnu")
    parser.add_argument("--out", type=pathlib.Path, default=RESULTS / "loops")
    arguments = parser.parse_args()
    objdump = tool("llvm-objdump", arguments.objdump)
    mca = tool("llvm-mca", arguments.mca)
    arguments.out.mkdir(parents=True, exist_ok=True)
    functions = disassemble(objdump, arguments.binary)
    rows = []
    for name, instructions in functions.items():
        match = KERNEL.search(name)
        if not match or match.group(1) != arguments.namespace:
            continue
        namespace, kernel, width, linear, chains = match.groups()
        # Local mode runs on the signed type and tracks every cell; the other modes share the
        # unsigned instantiation.
        mode = "edge" if width.startswith("unsigned") else "local"
        width = {"char": "i8", "short": "i16", "int": "i32"}[width.split()[-1]]
        if chains:
            kernel = f"{kernel}{chains}"
        gaps = "linear" if linear == "true" else "affine"
        loops = []
        for start, end in leaf_loops(instructions):
            body = instructions[start:end + 1]
            vector = sum(is_dp_op(m, o) for _, m, o in body)
            if vector >= arguments.min_vector:
                loops.append((vector, start, end))
        loops.sort(reverse=True)
        loops = loops[:arguments.max_loops]
        for rank, (vector, start, end) in enumerate(loops, 1):
            body = instructions[start:end + 1]
            stem = f"{kernel}_{width}_{mode}_{gaps}" + ("" if rank == 1 else f"_{rank}")
            text = mca_text(body)
            (arguments.out / f"{stem}.s").write_text(text)
            model, report = run_mca(mca, arguments.cpu, arguments.triple, text)
            (arguments.out / f"{stem}.mca").write_text(report)
            counts = classify(body)
            row = {"binary": pathlib.Path(arguments.binary).name, "namespace": namespace, "kernel": kernel, "width": width,
                   "mode": mode, "gaps": gaps, "rank": rank, "function": name[:120], "start": f"{body[0][0]:x}",
                   "end": f"{body[-1][0]:x}", "bytes": body[-1][0] - body[0][0], "instructions": len(body) - counts["branches"],
                   **counts, **model}
            rows.append(row)
            print(f"{stem:<40} {row['instructions']:4d} instr  {row['uops']:>4} uops  rthroughput {row['block_rthroughput']:>6}"
                  f"  loads {counts['loads']:3d} stores {counts['stores']:3d} shuffles {counts['shuffles']:3d}"
                  f"  spills {counts['spills']:2d}  regs {counts['vector_registers']:2d}  {row['top_resource']} {row['top_resource_pressure']}")
    if not rows:
        sys.exit(f"no kernel functions found in namespace {arguments.namespace}")
    path = arguments.out / "loops.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} loops) and the .s/.mca files beside it")


if __name__ == "__main__":
    main()
