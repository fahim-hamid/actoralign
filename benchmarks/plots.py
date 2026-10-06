#!/usr/bin/env python3
"""Draw the paper figures from the CSV files in benchmark-results/.

Every figure writes <name>.pdf and <name>.csv (exactly the plotted numbers) into
benchmark-results/figures/. Figures whose data is missing are skipped with a message.
"""

import argparse
import csv
import pathlib
import statistics

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = pathlib.Path(__file__).resolve().parents[1]
RESULTS = ROOT / "benchmark-results"
KERNELS = ["striped", "scan", "antidiagonal", "interseq"]
BASELINE = "scan"
LENGTHS = {"tiny_many": 128, "short_many": 256, "medium_uniform": 1024, "uniform_2048": 2048, "uniform_4096": 4096,
           "long_uniform": 8192}
DATASET_LENGTHS = {name.replace("_", "-"): length for name, length in LENGTHS.items()}
CASES = [(mode, gaps) for mode in ("local", "global", "overlap", "query-fixed", "target-fixed") for gaps in ("linear", "affine")]


def read(name):
    path = RESULTS / name
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write(name, rows, out):
    if not rows:
        return
    with (out / f"{name}.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def save(figure, name, out, rows):
    figure.tight_layout()
    figure.savefig(out / f"{name}.pdf")
    plt.close(figure)
    write(name, rows, out)
    print(f"wrote {name} ({len(rows)} rows)")


def kernel_rows(kernels, **match):
    return [row for row in kernels if all(row.get(key) == str(value) for key, value in match.items())]


def fig1_kernel_grid(kernels, out):
    rows = kernel_rows(kernels, suite="kernels", dataset="uniform_2048", width="auto", batch=0, trace=0)
    table = {(r["kernel"], r["mode"], r["gaps"]): float(r["gcups_median"]) for r in rows}
    if not any(key[0] in KERNELS for key in table):
        return print("fig1: no uniform_2048 kernel rows")
    figure, (heat, bars) = plt.subplots(1, 2, figsize=(12, 4.2), gridspec_kw={"width_ratios": [1.4, 1]})
    matrix = [[table.get((kernel, mode, gaps), float("nan")) for mode, gaps in CASES] for kernel in KERNELS]
    image = heat.imshow(matrix, aspect="auto", cmap="viridis")
    heat.set_xticks(range(len(CASES)), [f"{m}\n{g}" for m, g in CASES], fontsize=7)
    heat.set_yticks(range(len(KERNELS)), KERNELS)
    for i, row in enumerate(matrix):
        for j, value in enumerate(row):
            if value == value:
                heat.text(j, i, f"{value:.1f}", ha="center", va="center", fontsize=7, color="w")
    figure.colorbar(image, ax=heat, label="GCUPS")
    heat.set_title("single-core throughput, 2048 nt pairs")
    width = 0.8 / 4
    for index, kernel in enumerate([k for k in KERNELS if k != BASELINE]):
        speedups = [table.get((kernel, m, g), float("nan")) / table.get((BASELINE, m, g), float("nan")) for m, g in CASES]
        bars.bar([x + index * width for x in range(len(CASES))], speedups, width, label=kernel)
    bars.set_xticks([x + 1.5 * width for x in range(len(CASES))], [f"{m}\n{g}" for m, g in CASES], fontsize=7)
    bars.set_ylabel(f"speedup over {BASELINE}")
    bars.legend(fontsize=8)
    data = [{"kernel": k, "mode": m, "gaps": g, "gcups": table.get((k, m, g), ""),
             f"speedup_over_{BASELINE}": table.get((k, m, g), float("nan")) / table.get((BASELINE, m, g), float("nan"))}
            for k in KERNELS for m, g in CASES if (k, m, g) in table]
    save(figure, "fig1_kernel_grid", out, data)


def fig2_length(kernels, out):
    rows = [r for r in kernel_rows(kernels, suite="kernels", width="auto", batch=0, trace=0) if r["dataset"] in LENGTHS]
    if not rows:
        return print("fig2: no uniform-length rows")
    panels = [(m, g) for m in ("local", "global") for g in ("linear", "affine")]
    figure, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
    data = []
    for axis, (mode, gaps) in zip(axes, panels):
        for kernel in KERNELS + ["automatic"]:
            points = sorted((LENGTHS[r["dataset"]], float(r["gcups_median"])) for r in rows
                            if r["kernel"] == kernel and r["mode"] == mode and r["gaps"] == gaps)
            if not points:
                continue
            axis.plot([p[0] for p in points], [p[1] for p in points], marker="o", ms=3,
                      ls="--" if kernel == "automatic" else "-", label=kernel)
            data += [{"mode": mode, "gaps": gaps, "kernel": kernel, "length": x, "gcups": y} for x, y in points]
        axis.set_xscale("log", base=2)
        axis.set_title(f"{mode} {gaps}")
        axis.set_xlabel("sequence length (nt)")
    axes[0].set_ylabel("GCUPS")
    axes[-1].legend(fontsize=7)
    save(figure, "fig2_length", out, data)


def fig3_occupancy_width(kernels, out):
    occupancy = kernel_rows(kernels, suite="kernels", dataset="occupancy", kernel="interseq", width="auto", trace=0)
    widths = [r for r in kernel_rows(kernels, suite="kernels", batch=0, trace=0)
              if r["width"] in ("i16", "i32") and r["dataset"] in ("medium_uniform", "long_uniform")]
    if not occupancy and not widths:
        return print("fig3: no occupancy or width rows")
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 3.8))
    data = []
    for mode, gaps in [(m, g) for m in ("local", "global") for g in ("linear", "affine")]:
        points = sorted((int(r["batch"]) or 16, float(r["gcups_median"])) for r in occupancy
                        if r["mode"] == mode and r["gaps"] == gaps)
        if points:
            left.plot([p[0] for p in points], [p[1] for p in points], marker="o", label=f"{mode} {gaps}")
            data += [{"panel": "occupancy", "mode": mode, "gaps": gaps, "targets_per_batch": x, "gcups": y} for x, y in points]
    left.set_xscale("log", base=2)
    left.set_xlabel("targets per interseq batch")
    left.set_ylabel("GCUPS")
    left.legend(fontsize=7)
    ratios = {}
    for r in widths:
        ratios.setdefault((r["dataset"], r["kernel"], r["mode"], r["gaps"]), {})[r["width"]] = float(r["gcups_median"])
    labels, values = [], []
    for (dataset, kernel, mode, gaps), pair in sorted(ratios.items()):
        if "i16" in pair and "i32" in pair and mode in ("local", "global"):
            labels.append(f"{kernel}\n{mode[:3]} {gaps[:3]} {LENGTHS[dataset]}")
            values.append(pair["i16"] / pair["i32"])
            data.append({"panel": "width", "dataset": dataset, "kernel": kernel, "mode": mode, "gaps": gaps,
                         "gcups_i16": pair["i16"], "gcups_i32": pair["i32"], "ratio": pair["i16"] / pair["i32"]})
    right.bar(range(len(values)), values)
    right.axhline(2.0, color="k", lw=0.8, ls=":")
    right.set_xticks(range(len(labels)), labels, fontsize=5, rotation=90)
    right.set_ylabel("i16 / i32 throughput")
    save(figure, "fig3_occupancy_width", out, data)


def fig4_scaling(summary, out):
    rows = [r for r in summary if r["experiment"] in ("scaling", "scaling-reads") and r["tool"] == "actoralign"]
    if not rows:
        return print("fig4: no scaling rows")
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 3.8))
    data = []
    series = {}
    for r in rows:
        series.setdefault((r["dataset"], r["mode"], r["gaps"]), []).append((int(r["threads"]), float(r["gcups_median"]), r))
    for (dataset, mode, gaps), points in sorted(series.items()):
        points.sort()
        left.plot([p[0] for p in points], [p[1] for p in points], marker="o", ms=3, label=f"{dataset} {mode} {gaps}")
        base = points[0]
        efficiency = [(p[0], (p[1] / base[1]) / (p[0] / base[0])) for p in points]
        right.plot([e[0] for e in efficiency], [e[1] for e in efficiency], marker="o", ms=3)
        data += [{"dataset": dataset, "mode": mode, "gaps": gaps, "threads": p[0], "gcups": p[1],
                  "wall_s": p[2]["wall_median_s"], "cpu_s": p[2]["cpu_median_s"], "efficiency": e[1]}
                 for p, e in zip(points, efficiency)]
    for axis in (left, right):
        axis.set_xscale("log", base=2)
        axis.set_xlabel("cores")
    left.set_ylabel("GCUPS")
    right.set_ylabel("parallel efficiency")
    right.set_ylim(0, 1.1)
    left.legend(fontsize=6)
    sockets = [{"key": r["key"], "threads": r["threads"], "cpuset": r["cpuset"], "gcups": r["gcups_median"]}
               for r in summary if r["experiment"] == "sockets"]
    write("fig4_sockets", sockets, out)
    save(figure, "fig4_scaling", out, data)


def fig5_executors(kernels, summary, out):
    executors = kernel_rows(kernels, suite="executors")
    caf = [r for r in summary if r["experiment"] == "caf"]
    if not executors and not caf:
        return print("fig5: no executor rows")
    datasets = sorted({r["dataset"] for r in executors} | {r["dataset"].replace("-", "_") for r in caf})
    figure, axes = plt.subplots(1, max(1, len(datasets)), figsize=(5.5 * max(1, len(datasets)), 3.8), squeeze=False)
    data = []
    for axis, dataset in zip(axes[0], datasets):
        for threads in sorted({int(r["threads"]) for r in executors} | {int(r["threads"]) for r in caf}):
            for label, rows in (("direct" if threads == 1 else "pool", [r for r in executors if r["dataset"] == dataset and int(r["threads"]) == threads]),
                                ("caf", [r for r in caf if r["dataset"].replace("-", "_") == dataset and int(r["threads"]) == threads])):
                points = sorted((int(r["batch"]) or 1024, float(r["gcups_median"])) for r in rows
                                if r["mode"] == "local" and r["gaps"] == "linear")
                if not points:
                    continue
                axis.plot([p[0] for p in points], [p[1] for p in points], marker="o", ms=3,
                          ls="-" if label == "caf" else "--", label=f"{label} t{threads}")
                data += [{"dataset": dataset, "executor": label, "threads": threads, "batch_limit": x, "gcups": y}
                         for x, y in points]
        axis.set_xscale("log", base=2)
        axis.set_xlabel("batch limit (1024 = automatic)")
        axis.set_ylabel("GCUPS")
        axis.set_title(f"{dataset} local linear")
        axis.legend(fontsize=6, ncol=2)
    save(figure, "fig5_executors", out, data)


def fig6_pipeline(kernels, summary, out):
    formats = [r for r in summary if r["experiment"] == "formats"]
    trace = kernel_rows(kernels, suite="kernels", kernel="automatic", width="auto", batch=0)
    if not formats and not trace:
        return print("fig6: no format or trace rows")
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 3.8))
    data = []
    stages = ["score", "paf", "sam", "bam", "blast-xml", "emboss-pair"]
    for gaps in ("linear", "affine"):
        walls = [next((float(r["wall_median_s"]) for r in formats if r["stage"] == s and r["gaps"] == gaps), float("nan")) for s in stages]
        cpus = [next((float(r["cpu_median_s"]) for r in formats if r["stage"] == s and r["gaps"] == gaps), float("nan")) for s in stages]
        offset = 0 if gaps == "linear" else 0.4
        left.bar([x + offset for x in range(len(stages))], walls, 0.4, label=f"wall {gaps}")
        data += [{"panel": "formats", "gaps": gaps, "stage": s, "wall_s": w, "cpu_s": c} for s, w, c in zip(stages, walls, cpus)]
    left.set_xticks([x + 0.2 for x in range(len(stages))], stages, fontsize=7)
    left.set_ylabel("wall seconds, 64 cores")
    left.legend(fontsize=7)
    pairs = {}
    for r in trace:
        pairs.setdefault((r["dataset"], r["mode"], r["gaps"]), {})[r["trace"]] = float(r["gcups_median"])
    labels, values = [], []
    for (dataset, mode, gaps), pair in sorted(pairs.items()):
        if "0" in pair and "1" in pair:
            labels.append(f"{dataset.replace('identity_', 'id ')}\n{mode[:3]} {gaps[:3]}")
            values.append(1 - pair["1"] / pair["0"])
            data.append({"panel": "trace", "dataset": dataset, "mode": mode, "gaps": gaps, "gcups_score": pair["0"],
                         "gcups_with_traceback": pair["1"], "traceback_share": 1 - pair["1"] / pair["0"]})
    right.bar(range(len(values)), values)
    right.set_xticks(range(len(labels)), labels, fontsize=6, rotation=90)
    right.set_ylabel("time share of traceback")
    save(figure, "fig6_pipeline", out, data)


def fig7_memory(summary, out):
    threads = [r for r in summary if r["experiment"] == "scaling" and r["dataset"] == "human-500-5000"
               and r["mode"] == "local" and r["gaps"] == "linear"]
    lengths = [r for r in summary if r["experiment"] == "memory" and r["dataset"] in DATASET_LENGTHS]
    if not threads and not lengths:
        return print("fig7: no memory rows")
    figure, (left, right) = plt.subplots(1, 2, figsize=(11, 3.8))
    data = []
    points = sorted((int(r["threads"]), int(r["max_rss_bytes"]) / 2**20) for r in threads)
    left.plot([p[0] for p in points], [p[1] for p in points], marker="o")
    left.set_xscale("log", base=2)
    left.set_xlabel("cores")
    left.set_ylabel("peak RSS (MiB), human-500-5000 score only")
    data += [{"panel": "threads", "threads": x, "max_rss_mib": y} for x, y in points]
    for stage in ("score", "paf"):
        points = sorted((DATASET_LENGTHS[r["dataset"]], int(r["max_rss_bytes"]) / 2**20) for r in lengths if r["stage"] == stage)
        if points:
            right.plot([p[0] for p in points], [p[1] for p in points], marker="o", label=stage)
            data += [{"panel": "length", "stage": stage, "length": x, "max_rss_mib": y} for x, y in points]
    right.set_xscale("log", base=2)
    right.set_xlabel("sequence length (nt), 64 cores")
    right.set_ylabel("peak RSS (MiB)")
    right.legend(fontsize=7)
    save(figure, "fig7_memory", out, data)


def fig8_tools(kernels, summary, out):
    libs = [r for r in kernel_rows(kernels, suite="kernels", dataset="uniform_2048", batch=0, trace=0)
            if r["width"] in ("lib", "auto") and r["kernel"] not in ("scan", "antidiagonal", "automatic")]
    tools = [r for r in summary if r["experiment"] == "tools"]
    if not libs and not tools:
        return print("fig8: no tool rows")
    figure, (left, right) = plt.subplots(1, 2, figsize=(13, 4))
    data = []
    panels = [(m, g) for m in ("local", "global") for g in ("linear", "affine")]
    names = sorted({r["kernel"] for r in libs}, key=lambda k: (k not in KERNELS, k))
    width = 0.8 / max(1, len(names))
    for index, name in enumerate(names):
        values = [next((float(r["gcups_median"]) for r in libs if r["kernel"] == name and r["mode"] == m and r["gaps"] == g), 0)
                  for m, g in panels]
        left.bar([x + index * width for x in range(len(panels))], values, width, label=name)
        data += [{"panel": "libraries", "library": name, "mode": m, "gaps": g, "gcups": v} for (m, g), v in zip(panels, values) if v]
    left.set_xticks([x + 0.4 for x in range(len(panels))], [f"{m} {g}" for m, g in panels], fontsize=7)
    left.set_ylabel("GCUPS, one core, 2048 nt pairs")
    left.legend(fontsize=6, ncol=2)
    tool_names = sorted({r["tool"] for r in tools}, key=lambda t: (t != "actoralign", t))
    groups = sorted({(r["dataset"], r["gaps"], int(r["threads"])) for r in tools})
    width = 0.8 / max(1, len(tool_names))
    for index, tool in enumerate(tool_names):
        values = [next((float(r["gcups_median"]) for r in tools if r["tool"] == tool and (r["dataset"], r["gaps"], int(r["threads"])) == g), 0)
                  for g in groups]
        right.bar([x + index * width for x in range(len(groups))], values, width, label=tool)
        data += [{"panel": "programs", "tool": tool, "dataset": g[0], "gaps": g[1], "threads": g[2], "gcups": v}
                 for g, v in zip(groups, values) if v]
    right.set_xticks([x + 0.4 for x in range(len(groups))], [f"{d}\n{g} t{t}" for d, g, t in groups], fontsize=6)
    right.set_yscale("log")
    right.set_ylabel("GCUPS (log)")
    right.legend(fontsize=6, ncol=2)
    save(figure, "fig8_tools", out, data)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=pathlib.Path, default=RESULTS / "figures")
    arguments = parser.parse_args()
    arguments.out.mkdir(parents=True, exist_ok=True)
    kernels = read("kernels_summary.csv")
    summary = read("summary.csv")
    fig1_kernel_grid(kernels, arguments.out)
    fig2_length(kernels, arguments.out)
    fig3_occupancy_width(kernels, arguments.out)
    fig4_scaling(summary, arguments.out)
    fig5_executors(kernels, summary, arguments.out)
    fig6_pipeline(kernels, summary, arguments.out)
    fig7_memory(summary, arguments.out)
    fig8_tools(kernels, summary, arguments.out)


if __name__ == "__main__":
    main()
