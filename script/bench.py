#!/usr/bin/env python3

"""Random-lookup benchmarks (`sshash bench`) for all benchmark datasets,
k=31 and k=63. Each run reports both the one-at-a-time ("serial") and the
batched lookup engines, so no separate invocation is needed for batched
queries. On Linux, the index is backed by huge pages (--hugepages), the
configuration used in the paper; set SSHASH_NO_HUGEPAGES to disable.
Run from a cmake build directory of this repository."""

import subprocess
import sys
from pathlib import Path

import common

if len(sys.argv) < 3:
    print("Usage: python3 bench.py <log_label> <input_index_dir>")
    sys.exit(1)

log_label = sys.argv[1]
index_dir = Path(sys.argv[2]).resolve()
results_dir = Path(f"results-{log_label}")


def run_bench(k, runs=3):
    out_dir = results_dir / f"k{k}"
    out_dir.mkdir(parents=True, exist_ok=True)
    log_file = out_dir / "bench.log"
    json_file = out_dir / "bench.json"

    for dataset in common.datasets:
        index_path = index_dir / f"{dataset}.k{k}.sshash"

        print(f"\n>>> Benchmarking {dataset} (k={k})\n")
        for i in range(runs):
            print(f"  ==> run {i+1}/{runs}")
            cmd = ["./sshash", "bench", "-i", str(index_path)]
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
run_bench(31)

# --- Build for k=63 ---
common.build_project(max_k63=True)
run_bench(63)

# --- Restore to default ---
common.build_project(max_k63=False)

print("\n All SSHash benchmark runs completed successfully. \n")
