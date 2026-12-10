#!/usr/bin/env python3
"""Draw the paper figures from the tables that `benchmark.py tables` writes.

    plots.py [--quick] [--results DIR]

Reads only <results>/tables/eNN_name.csv and writes <results>/figures/eNN_name.pdf; the table is
the figure's data. A figure whose table has no measured rows is skipped with a message.
"""

import argparse
import csv
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.dont_write_bytecode = True  # importing the runner must not leave a cache directory here
import benchmark  # noqa: E402

OURS = ["striped", "scan", "antidiagonal", "interseq"]
LIBRARIES = ["parasail-striped", "parasail-scan", "ssw", "opal", "ksw2", "wfa2"]
MODES = ["local", "global", "overlap", "query-fixed", "target-fixed"]
GAPS = ["linear", "affine"]
BATCHES = ["1", "2", "4", "8", "16", "32", "64", "0"]


def table(directory, name):
    """Measured rows of a table, numbers converted; an empty list when there are none."""
    path = directory / "tables" / f"{name}.csv"
    if not path.exists():
        return []
    with path.open(newline="") as handle:
        rows = [row for row in csv.DictReader(handle) if row["status"] == "ok"]
    for row in rows:
        for key, value in row.items():
            try:
                row[key] = float(value) if key not in ("batch", "threads", "dataset", "family", "commit", "length", "identity") else value
            except ValueError:
                pass
    return rows


def pick(rows, **match):
    return [row for row in rows if all(str(row.get(key, "")) == str(value) for key, value in match.items())]


def batch_label(batch):
    return "auto" if batch == "0" else batch


def save(figure, directory, name):
    out = directory / "figures"
    out.mkdir(parents=True, exist_ok=True)
    figure.tight_layout()
    figure.savefig(out / f"{name}.pdf")
    plt.close(figure)
    print(f"wrote {out / name}.pdf")


def e01_grid(rows, directory):
    kernels = [k for k in OURS + ["automatic"] + LIBRARIES if pick(rows, kernel=k)]
    cases = [(mode, gaps) for mode in MODES for gaps in GAPS]
    matrix = [[next((r["gcups_median"] for r in pick(rows, kernel=k, mode=m, gaps=g)), float("nan")) for m, g in cases]
              for k in kernels]
    figure, axis = plt.subplots(figsize=(9, 0.42 * len(kernels) + 1.4))
    image = axis.imshow(matrix, aspect="auto", cmap="viridis")
    axis.set_xticks(range(len(cases)), [f"{m}\n{g}" for m, g in cases], fontsize=7)
    axis.set_yticks(range(len(kernels)), kernels, fontsize=8)
    for i, line in enumerate(matrix):
        for j, value in enumerate(line):
            axis.text(j, i, f"{value:.1f}" if value == value else "n/a", ha="center", va="center", fontsize=7,
                      color="w" if value == value else "0.5")
    figure.colorbar(image, ax=axis, label="GCUPS")
    axis.set_title("one core, 2048 nt pairs", fontsize=9)
    save(figure, directory, "e01_grid")


def e02_length(rows, directory):
    rows = [row for row in rows if row["length"]]
    figure, axes = plt.subplots(1, 4, figsize=(14, 3.6), sharey=True)
    for axis, (mode, gaps) in zip(axes, [(m, g) for m in ("local", "global") for g in GAPS]):
        panel = pick(rows, mode=mode, gaps=gaps)
        for kernel in OURS + ["automatic"]:
            points = sorted((int(r["length"]), r["gcups_median"]) for r in pick(panel, kernel=kernel))
            if points:
                axis.plot(*zip(*points), marker="o", ms=3, ls="--" if kernel == "automatic" else "-", label=kernel)
        lengths = sorted({int(r["length"]) for r in panel if r["kernel"] in LIBRARIES})
        best = [max(r["gcups_median"] for r in pick(panel, length=length) if r["kernel"] in LIBRARIES) for length in lengths]
        if lengths:
            axis.plot(lengths, best, color="k", ls=":", marker="x", ms=4, label="best library")
        axis.set_xscale("log", base=2)
        axis.set_title(f"{mode} {gaps}", fontsize=9)
        axis.set_xlabel("sequence length (nt)")
    axes[0].set_ylabel("GCUPS, one core")
    axes[-1].legend(fontsize=7)
    save(figure, directory, "e02_length")


def e03_width(rows, directory):
    widths = ["auto", "i8", "i16", "i32"]
    figure, axes = plt.subplots(1, 3, figsize=(14, 3.8))
    for axis, mode in zip(axes, ("local", "global")):
        groups = [(d, k) for d in ("pair_256", "pair_2048", "identity_99") for k in ("interseq", "striped")]
        for index, width in enumerate(widths):
            # A byte pass that saturates most targets stops early; its rate says nothing.
            values = [next((r["gcups_median"] for r in pick(rows, dataset=d, kernel=k, mode=mode, gaps="affine",
                                                             width=width, batch="0")
                            if width != "i8" or float(r.get("saturated") or 0) < 0.5), 0) for d, k in groups]
            axis.bar([x + index * 0.2 for x in range(len(groups))], values, 0.2, label=width)
        axis.set_xticks([x + 0.3 for x in range(len(groups))], [f"{d}\n{k}" for d, k in groups], fontsize=7)
        axis.set_title(f"{mode} affine, forced width", fontsize=9)
        axis.set_ylabel("GCUPS, one core")
        axis.legend(fontsize=7)
    for mode in ("local", "global"):
        for gaps in GAPS:
            limited = {r["batch"]: r["gcups_median"] for r in pick(rows, dataset="pair_2048", kernel="interseq", mode=mode,
                                                                  gaps=gaps, width="auto")}
            points = [(batch_label(b), limited[b]) for b in BATCHES if b in limited]
            if points:
                axes[2].plot(*zip(*points), marker="o", ms=3, label=f"{mode} {gaps}")
    axes[2].set_xlabel("batch limit (targets per batch)")
    axes[2].set_ylabel("GCUPS, one core")
    axes[2].set_title("interseq occupancy, 2048 nt", fontsize=9)
    axes[2].legend(fontsize=7)
    save(figure, directory, "e03_width")


def e04_identity(rows, directory):
    figure, axes = plt.subplots(1, 2, figsize=(9, 3.6), sharey=True)
    for axis, mode in zip(axes, ("local", "global")):
        for kernel, trace, label in [("automatic", 0, "actoralign"), ("automatic", 1, "actoralign + traceback"),
                                     ("parasail-striped", 0, "parasail striped"), ("parasail-scan", 0, "parasail scan"),
                                     ("wfa2", 0, "WFA2")]:
            points = sorted((int(r["identity"]), r["gcups_median"]) for r in rows
                            if r["kernel"] == kernel and r["mode"] == mode and int(float(r.get("trace") or 0)) == trace)
            if points:
                axis.plot(*zip(*points), marker="o", ms=3, label=label)
        axis.set_yscale("log")
        axis.set_xlabel("identity (%)")
        axis.set_title(f"{mode} affine, 8192 nt", fontsize=9)
    axes[0].set_ylabel("GCUPS, one core")
    axes[-1].legend(fontsize=7)
    save(figure, directory, "e04_identity")


def e05_scaling(rows, directory):
    figure, (rate, efficiency) = plt.subplots(1, 2, figsize=(14, 4))
    series = sorted({(r["executor"], r["dataset"], r["mode"], r["gaps"]) for r in rows})
    for executor, dataset, mode, gaps in series:
        points = sorted((int(r["threads"]), r["gcups_median"], r.get("efficiency", "")) for r in
                        pick(rows, executor=executor, dataset=dataset, mode=mode, gaps=gaps))
        style = {"ls": "-" if executor == "caf" else ":", "marker": "o", "ms": 3}
        name = "thread pool" if executor != "caf" else "actoralign"
        rate.plot([p[0] for p in points], [p[1] for p in points], label=f"{name} {dataset} {mode} {gaps}", **style)
        scaled = [(p[0], p[2]) for p in points if p[2] != ""]
        if scaled:
            efficiency.plot(*zip(*scaled), **style)
    for axis in (rate, efficiency):
        axis.set_xscale("log", base=2)
        axis.set_xlabel("threads")
    rate.set_yscale("log")
    rate.set_ylabel("GCUPS")
    efficiency.set_ylabel("parallel efficiency")
    efficiency.set_ylim(0, 1.1)
    efficiency.legend(*rate.get_legend_handles_labels(), fontsize=6, loc="upper left", bbox_to_anchor=(1.01, 1))
    save(figure, directory, "e05_scaling")


def e06_overhead(rows, directory):
    rows = [row for row in rows if not row["dataset"].endswith("-q1")]
    datasets = sorted({r["family"] for r in rows})
    figure, axes = plt.subplots(1, max(len(datasets), 1), figsize=(6 * max(len(datasets), 1), 5), squeeze=False)
    for axis, dataset in zip(axes[0], datasets):
        for threads in sorted({int(r["threads"]) for r in rows}):
            for executor, column, style in (("caf", "gcups_median", "-"), ("caf", "gcups_net", "--"), ("pool", "gcups_median", ":")):
                family = [r for r in pick(rows, family=dataset, threads=threads)
                          if (r["executor"] == "caf") == (executor == "caf") and r.get(column, "") != ""]
                limited = {r["batch"]: r[column] for r in family}
                points = [(batch_label(b), limited[b]) for b in BATCHES if b in limited]
                name = {"gcups_net": "actoralign less start-up", "gcups_median": "actoralign"}[column] if executor == "caf" else "thread pool"
                if points:
                    axis.plot(*zip(*points), ls=style, marker="o", ms=3, label=f"{name}, {threads} threads")
        axis.set_yscale("log")
        axis.set_xlabel("batch limit (targets per batch)")
        axis.set_ylabel("GCUPS")
        axis.set_title(dataset, fontsize=9)
        axis.legend(fontsize=6, loc="upper center", bbox_to_anchor=(0.5, -0.18), ncol=2)
    save(figure, directory, "e06_overhead")


def e09_tools(rows, directory):
    tools = [t for t in ("actoralign", "sw-actors", "parasail", "seqan", "swipe") if pick(rows, tool=t)]
    counts = sorted({int(r["threads"]) for r in rows})
    figure, axes = plt.subplots(1, max(len(counts), 1), figsize=(6 * max(len(counts), 1), 4), squeeze=False)
    for axis, threads in zip(axes[0], counts):
        panel = pick(rows, threads=threads)
        groups = sorted({(r["dataset"], r["gaps"]) for r in panel})
        for index, tool in enumerate(tools):
            values = [next((r["gcups_median"] for r in pick(panel, tool=tool, dataset=d, gaps=g)), 0) for d, g in groups]
            axis.bar([x + index * 0.8 / len(tools) for x in range(len(groups))], values, 0.8 / len(tools), label=tool)
        axis.set_xticks([x + 0.3 for x in range(len(groups))], [f"{d}\n{g}" for d, g in groups], fontsize=7)
        axis.set_yscale("log")
        axis.set_ylabel("GCUPS")
        axis.set_title(f"local alignment with traceback, {threads} threads", fontsize=9)
        axis.legend(fontsize=7)
    save(figure, directory, "e09_tools")


FIGURES = {"e01_grid": e01_grid, "e02_length": e02_length, "e03_width": e03_width, "e04_identity": e04_identity,
           "e05_scaling": e05_scaling, "e06_overhead": e06_overhead, "e09_tools": e09_tools}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--quick", action="store_true", help="draw from benchmark-results/quick/")
    parser.add_argument("--results", type=pathlib.Path, help="results directory (default benchmark-results/<commit>)")
    arguments = parser.parse_args()
    directory = arguments.results or benchmark.ROOT / "benchmark-results" / ("quick" if arguments.quick else benchmark.commit_id())
    for name, draw in FIGURES.items():
        rows = table(directory, name)
        if rows:
            draw(rows, directory)
        else:
            print(f"{name}: no measured rows in {directory / 'tables'}")


if __name__ == "__main__":
    main()
