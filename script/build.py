#!/usr/bin/env python3

"""Build the SSHash indexes for all benchmark datasets, k=31 and k=63.
Run from a cmake build directory of this repository."""

import subprocess
import sys
from pathlib import Path

import common

if len(sys.argv) < 4:
    print("Usage: python3 build.py <log_label> <input_datasets_dir> <output_index_dir> [tmp_dir]")
    sys.exit(1)

log_label = sys.argv[1]
datasets_dir = Path(sys.argv[2]).resolve()
index_dir = Path(sys.argv[3]).resolve()
tmp_dir = Path(sys.argv[4]).resolve() if len(sys.argv) > 4 else datasets_dir / "tmp_dir"
results_dir = Path(f"results-{log_label}")
threads = common.num_threads()
g = common.build_ram_gb()


def build_sshash(k):
    out_dir = results_dir / f"k{k}"
    out_dir.mkdir(parents=True, exist_ok=True)

    log_file = out_dir / "build.log"
    json_file = out_dir / "build.json"
    time_file = out_dir / "build.time.log"

    for dataset in common.datasets:
        m_val = common.m_values[k][dataset]
        input_file = datasets_dir / f"{dataset}.k{k}.eulertigs.fa.gz"
        output_file = index_dir / f"{dataset}.k{k}"

        print(f"\n>>> Building {dataset} (k={k}, m={m_val})\n")

        # Clean tmp directory (should be empty after each build anyway)
        subprocess.run(f"rm -rf {tmp_dir}/*", shell=True, check=True)

        cmd = common.timed_cmd([
            "./sshash", "build",
            "-i", str(input_file),
            "-k", str(k),
            "-m", str(m_val),
            "-g", str(g),
            "-t", str(threads),
            "--verbose",
            "-d", str(tmp_dir),
            "-o", f"{output_file}.sshash"
        ], time_file)

        # Append stdout to .log, stderr to .json
        with open(log_file, "a") as log, open(json_file, "a") as js:
            subprocess.run(cmd, stdout=log, stderr=js, check=True)


# --- Main pipeline ---
index_dir.mkdir(parents=True, exist_ok=True)
results_dir.mkdir(parents=True, exist_ok=True)
tmp_dir.mkdir(parents=True, exist_ok=True)

# k = 31
common.build_project(max_k63=False)
build_sshash(31)

# k = 63
common.build_project(max_k63=True)
build_sshash(63)

# rebuild back to default
common.build_project(max_k63=False)

print("\n All SSHash indexes built successfully. \n")
