#!/usr/bin/env python3

"""Streaming-query benchmarks (`sshash query`) for all benchmark datasets,
k=31 and k=63, with both the one-at-a-time ("serial") engine and the
mini-batched engine (--batched). Results go to separate log files
(streaming-queries.serial.log / streaming-queries.batched.log) per k.
On Linux, the index is backed by huge pages (--hugepages), the
configuration used in the paper; set SSHASH_NO_HUGEPAGES to disable.

By default, queries the first SSHASH_MAX_READS reads (default 10^6) of
each file, pre-parsed in memory (--in-memory), so that the reported
time excludes all input and decompression overhead; set
SSHASH_END_TO_END to time reading the whole gzipped file instead.
Each configuration is run SSHASH_QUERY_RUNS times (default 3).

Run from a cmake build directory of this repository."""

import os
import subprocess
import sys
from pathlib import Path

import common

if len(sys.argv) < 4:
    print("Usage: python3 streaming_queries.py <log_label> <input_index_dir> <input_queries_dir>")
    sys.exit(1)

log_label = sys.argv[1]
index_dir = Path(sys.argv[2]).resolve()
query_dir = Path(sys.argv[3]).resolve()
results_dir = Path(f"results-{log_label}")

modes = ["serial", "batched"]

in_memory = "SSHASH_END_TO_END" not in os.environ
max_reads = os.environ.get("SSHASH_MAX_READS", "1000000")
runs = int(os.environ.get("SSHASH_QUERY_RUNS", "3"))


def run_streaming(k, runs=runs):
    out_dir = results_dir / f"k{k}"
    out_dir.mkdir(parents=True, exist_ok=True)

    for dataset in common.datasets:
        index_path = index_dir / f"{dataset}.k{k}.sshash"
        query_path = query_dir / f"{common.queries[dataset]}.fastq.gz"

        for mode in modes:
            log_file = out_dir / f"streaming-queries.{mode}.log"
            json_file = out_dir / f"streaming-queries.{mode}.json"

            print(f"\n>>> Benchmarking {dataset} (k={k}, {mode})\n")
            for i in range(runs):
                print(f"  ==> run {i+1}/{runs}")
                cmd = ["./sshash", "query", "-i", str(index_path), "-q", str(query_path)]
                if mode == "batched":
                    cmd.append("--batched")
                if in_memory:
                    cmd.extend(["--in-memory", "--max-reads", max_reads])
                if common.use_hugepages():
                    cmd.append("--hugepages")
                # Append stdout to .log, stderr to .json
                with open(log_file, "a") as log, open(json_file, "a") as js:
                    subprocess.run(cmd, stdout=log, stderr=js, check=True)


# ------------------------------
#   Prepare directories
# ------------------------------
results_dir.mkdir(parents=True, exist_ok=True)
index_dir.mkdir(parents=True, exist_ok=True)

# ------------------------------
#   Run benchmarks
# ------------------------------

# --- Build for k=31 ---
common.build_project(max_k63=False)
run_streaming(31)

# --- Build for k=63 ---
common.build_project(max_k63=True)
run_streaming(63)

# --- Restore to default ---
common.build_project(max_k63=False)

print("\n All SSHash streaming-query runs completed successfully. \n")
