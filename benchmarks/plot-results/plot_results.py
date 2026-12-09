#!/usr/bin/env python3

"""
Generate the paper plots from a results directory produced by
script/run_experiments.sh (structure and naming as in
benchmarks/results-09-12-26):

    <results_dir>/k{31,63}/bench.json
    <results_dir>/k{31,63}/streaming-queries.{serial,batched}.json
    <results_dir>/k{31,63}/build.log        (optional: index space)
    <results_dir>/k{31,63}/build.time.log   (optional: build peak RAM)

Outputs (style of the SSHash v2 paper: grouped bars per collection,
one panel per k):

    queries.pdf          (a,b) positive lookups, (c,d) negative lookups,
                         (e,f) streaming queries -- one-at-a-time vs batched
    space-and-build.pdf  (a,b) index space in bits/k-mer,
                         (c,d) construction peak RAM in GB
                         (generated only if the build logs are present)

Usage: python3 plot_results.py <results_dir> [-o <output_dir>]
       (default output: <results_dir>/plots)
"""

import argparse
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

# ------------------------------
#   Conventions
# ------------------------------

DATASETS = ["cod", "kestrel", "human", "ncbi-virus", "se", "hprc"]
LABELS = ["Cod", "Kestrel", "Human", "NCBI-v", "SE", "HPRC"]
KS = [31, 63]

# The paper's palette (mildyellow/mildblue of the TikZ figures):
# one-at-a-time = light yellow, batched = light blue.
COLOR_SERIAL = "#EEE1AB"   # mildyellow, deepened
COLOR_BATCHED = "#B9D4EE"  # mildblue, deepened
EDGE_SERIAL = "#DEC97C"    # mildyellowborder
EDGE_BATCHED = "#90B8E0"   # mildblueborder
COLOR_SINGLE = "#B9D4EE"   # single-series panels (space, build RAM)
EDGE_SINGLE = "#90B8E0"
EDGES = {COLOR_SERIAL: EDGE_SERIAL, COLOR_BATCHED: EDGE_BATCHED}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.size": 11,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
})


# ------------------------------
#   Parsing
# ------------------------------

def dataset_of(path_string):
    name = path_string.split("/")[-1]
    for d in DATASETS:
        if name.startswith(d + "."):
            return d
    return None


def load_json_lines(path):
    with open(path) as f:
        return [json.loads(line) for line in f if line.strip()]


def read_bench(results_dir, k):
    """bench.json: several runs per dataset; average them.
    Returns {dataset: {"pos_serial":..., "pos_batched":..., "neg_serial":..., "neg_batched":...}}"""
    path = results_dir / f"k{k}" / "bench.json"
    if not path.exists():
        return None
    acc = {d: {key: [] for key in ("pos_serial", "pos_batched", "neg_serial", "neg_batched")}
           for d in DATASETS}
    fields = {
        "pos_serial": "positive lookup (avg_nanosec_per_kmer)",
        "pos_batched": "positive lookup, batched (avg_nanosec_per_kmer)",
        "neg_serial": "negative lookup (avg_nanosec_per_kmer)",
        "neg_batched": "negative lookup, batched (avg_nanosec_per_kmer)",
    }
    for record in load_json_lines(path):
        d = dataset_of(record["index_filename"])
        if d is None:
            continue
        for key, field in fields.items():
            acc[d][key].append(float(record[field]))
    return {d: {key: sum(v) / len(v) for key, v in vals.items() if v}
            for d, vals in acc.items() if vals["pos_serial"]}


def read_streaming(results_dir, k):
    """streaming-queries.{serial,batched}.json: ns per k-mer from elapsed time.
    Returns {dataset: {"serial":..., "batched":...}}"""
    out = {}
    for mode in ("serial", "batched"):
        path = results_dir / f"k{k}" / f"streaming-queries.{mode}.json"
        if not path.exists():
            return None
        for record in load_json_lines(path):
            d = dataset_of(record["index_filename"])
            if d is None:
                continue
            ns = 1e6 * int(record["elapsed_millisec"]) / int(record["num_kmers"])
            out.setdefault(d, {})[mode] = ns
    return out or None


def read_space(results_dir, k):
    """build.log: the 'total: X [bits/kmer]' line of each build section
    (sections delimited by the echoed build command).
    Returns {dataset: bits_per_kmer}"""
    path = results_dir / f"k{k}" / "build.log"
    if not path.exists():
        return None
    out = {}
    current = None
    for line in path.read_text(errors="replace").splitlines():
        if "sshash" in line and " build " in line and " -i " in line:
            m = re.search(r"-i\s+(\S+)", line)
            current = dataset_of(m.group(1)) if m else None
        m = re.match(r"\s*total:\s*([0-9.]+)\s*\[bits/kmer\]", line)
        if m and current is not None:
            out[current] = float(m.group(1))  # last total of the section wins
    return out or None


def read_build_ram(results_dir, k):
    """build.time.log: GNU time -v blocks; peak RSS in GB per dataset.
    Returns {dataset: gigabytes}"""
    path = results_dir / f"k{k}" / "build.time.log"
    if not path.exists():
        return None
    out = {}
    current = None
    for line in path.read_text(errors="replace").splitlines():
        if "Command being timed" in line:
            m = re.search(r"-i\s+(\S+)", line)
            current = dataset_of(m.group(1)) if m else None
        m = re.search(r"Maximum resident set size \(kbytes\):\s*(\d+)", line)
        if m and current is not None:
            out[current] = int(m.group(1)) / (1024 * 1024)
    return out or None


# ------------------------------
#   Plotting (SSHash v2 paper style)
# ------------------------------

def style_axis(ax, caption):
    ax.set_axisbelow(True)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=8))
    ax.yaxis.grid(True, color="#dddddd", linewidth=0.8)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.tick_params(axis="x", length=0)
    ax.set_xlabel(caption, labelpad=10)


def panel_bars(ax, data, series, caption):
    """data: {dataset: {series_key: value}}; series: [(key, color), ...]."""
    datasets = [d for d in DATASETS if d in data]
    labels = [LABELS[DATASETS.index(d)] for d in datasets]
    n, s = len(datasets), len(series)
    width = 0.8 / s
    for j, (key, color) in enumerate(series):
        xs = [i - 0.4 + width * (j + 0.5) for i in range(n)]
        ax.bar(xs, [data[d][key] for d in datasets], width=width * 0.92, color=color,
               edgecolor=EDGES.get(color, EDGE_SINGLE), linewidth=0.7)
    ax.set_xticks(range(n))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontweight="bold")
    ax.set_xlim(-0.6, n - 0.4)
    ax.margins(y=0.08)
    style_axis(ax, caption)


def figure_legend(fig, entries, ncol):
    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=c,
                             edgecolor=EDGES.get(c, EDGE_SINGLE), linewidth=0.7)
               for _, c in entries]
    fig.legend(handles, [name for name, _ in entries], ncol=ncol,
               loc="upper center", frameon=False, bbox_to_anchor=(0.5, 1.0),
               handlelength=1.2, handleheight=1.2, columnspacing=1.6)


def plot_queries(results_dir, out_dir):
    rows = []  # (panel_name, getter) per row; each row has k=31 and k=63 panels
    bench = {k: read_bench(results_dir, k) for k in KS}
    streaming = {k: read_streaming(results_dir, k) for k in KS}
    if not any(bench.values()) and not any(streaming.values()):
        print("queries: no bench.json / streaming-queries json found -- skipped")
        return

    if all(bench.values()):
        rows.append(("Lookup$^+$", lambda k: {d: {"serial": v["pos_serial"], "batched": v["pos_batched"]}
                                              for d, v in bench[k].items()}))
        rows.append(("Lookup$^-$", lambda k: {d: {"serial": v["neg_serial"], "batched": v["neg_batched"]}
                                              for d, v in bench[k].items()}))
    if all(streaming.values()):
        rows.append(("streaming Lookup", lambda k: streaming[k]))

    fig, axes = plt.subplots(len(rows), 2, figsize=(7.2, 2.6 * len(rows)))
    if len(rows) == 1:
        axes = [axes]
    series = [("serial", COLOR_SERIAL), ("batched", COLOR_BATCHED)]
    panel = 0
    for r, (name, getter) in enumerate(rows):
        for c, k in enumerate(KS):
            caption = f"({chr(ord('a') + panel)}) {name}, k = {k}"
            panel_bars(axes[r][c], getter(k), series, caption)
            if c == 0:
                axes[r][c].set_ylabel("avg. ns/query")
            panel += 1
    figure_legend(fig, [("one-at-a-time", COLOR_SERIAL), ("batched", COLOR_BATCHED)], ncol=2)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    out = out_dir / "queries.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def plot_space_and_build(results_dir, out_dir):
    space = {k: read_space(results_dir, k) for k in KS}
    ram = {k: read_build_ram(results_dir, k) for k in KS}
    rows = []
    if all(space.values()):
        rows.append(("index space", space, "bits/k-mer"))
    else:
        print("space: no build.log with 'total: ... [bits/kmer]' found -- skipped")
    if all(ram.values()):
        rows.append(("construction peak RAM", ram, "GB"))
    else:
        print("build RAM: no build.time.log with GNU time output found -- skipped")
    if not rows:
        return

    fig, axes = plt.subplots(len(rows), 2, figsize=(7.2, 2.6 * len(rows)))
    if len(rows) == 1:
        axes = [axes]
    panel = 0
    for r, (name, per_k, unit) in enumerate(rows):
        for c, k in enumerate(KS):
            data = {d: {"value": v} for d, v in per_k[k].items()}
            caption = f"({chr(ord('a') + panel)}) {name}, k = {k}"
            panel_bars(axes[r][c], data, [("value", COLOR_SINGLE)], caption)
            if c == 0:
                axes[r][c].set_ylabel(unit)
            panel += 1
    fig.tight_layout(rect=(0, 0, 1, 0.99))
    out = out_dir / "space-and-build.pdf"
    fig.savefig(out)
    plt.close(fig)
    print(f"wrote {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results_dir", help="e.g., benchmarks/results-09-12-26")
    parser.add_argument("-o", "--output_dir", default=None,
                        help="default: <results_dir>/plots")
    args = parser.parse_args()

    results_dir = Path(args.results_dir)
    if not results_dir.is_dir():
        sys.exit(f"not a directory: {results_dir}")
    out_dir = Path(args.output_dir) if args.output_dir else results_dir / "plots"
    out_dir.mkdir(parents=True, exist_ok=True)

    plot_queries(results_dir, out_dir)
    plot_space_and_build(results_dir, out_dir)


if __name__ == "__main__":
    main()
