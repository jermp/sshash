"""
Shared configuration and helpers for the experiment scripts
(build.py, bench.py, streaming_queries.py).

The scripts are meant to be run from a cmake build directory of this
repository (they invoke `cmake ..` and `./sshash`), on either Linux/x86_64
or macOS/arm64 (Apple silicon): the compiler and the `time` wrapper are
auto-detected, and can be overridden with the environment variables below.

Environment variables:
  CXX                 C++ compiler to pass to cmake (default: /usr/bin/g++
                      on Linux if present, else the system c++).
  SSHASH_THREADS      threads for index construction (default: 32).
  SSHASH_BUILD_RAM_GB RAM budget in GB for index construction (default: 16).
  SSHASH_NO_HUGEPAGES set to disable --hugepages on Linux benchmarks.
  SSHASH_QUERY_SET    streaming query sets: high (default), low, or mixed.
  SSHASH_END_TO_END   set to time reading the whole gzipped query file
                      rather than pre-parsed in-memory reads (streaming
                      queries only).
  SSHASH_MAX_READS    reads queried per file with in-memory parsing
                      (default: 1000000).
  SSHASH_QUERY_RUNS   runs per streaming-query configuration (default: 3).
"""

import os
import shutil
import subprocess
import sys
from pathlib import Path

# ------------------------------
#   Datasets (the SSHash benchmark)
# ------------------------------

datasets = ["cod", "kestrel", "human", "ncbi-virus", "se", "hprc"]

m_values_k31 = {
    "cod": 20, "kestrel": 20, "human": 21, "ncbi-virus": 19, "se": 21, "hprc": 21
}

m_values_k63 = {
    "cod": 24, "kestrel": 24, "human": 25, "ncbi-virus": 23, "se": 31, "hprc": 31
}

m_values = {31: m_values_k31, 63: m_values_k63}

# Query files for streaming queries (mixed-hit set; the high-hit and
# low-hit alternatives are kept here for reference).
queries_high_hit = {
    "cod": "SRR12858649", "kestrel": "SRR11449743_1", "human": "SRR5833294",
    "ncbi-virus": "ncbi-queries", "se": "SRR27871075_1", "hprc": "SRR5833294"
}
queries_low_hit = {
    "cod": "SRR11449743_1", "kestrel": "SRR12858649", "human": "SRR5901135_1",
    "ncbi-virus": "SRR5833294", "se": "SRR5833294", "hprc": "SRR5901135_1"
}
queries_mixed_hit = {d: f"{d}-queries.mixed" for d in datasets}

# Select with SSHASH_QUERY_SET = high | low | mixed (default: high).
queries = {"high": queries_high_hit, "low": queries_low_hit,
           "mixed": queries_mixed_hit}[os.environ.get("SSHASH_QUERY_SET", "high")]

# ------------------------------
#   Platform helpers
# ------------------------------

is_linux = sys.platform.startswith("linux")
is_macos = sys.platform == "darwin"


def cxx_compiler():
    cxx = os.environ.get("CXX")
    if cxx:
        return cxx
    if is_linux and Path("/usr/bin/g++").exists():
        return "/usr/bin/g++"
    return shutil.which("c++") or "c++"


def num_threads():
    return int(os.environ.get("SSHASH_THREADS", 32))


def build_ram_gb():
    return int(os.environ.get("SSHASH_BUILD_RAM_GB", 16))


def use_hugepages():
    """--hugepages is Linux-only (a no-op flag elsewhere)."""
    return is_linux and "SSHASH_NO_HUGEPAGES" not in os.environ


def timed_cmd(cmd, time_file):
    """Wrap `cmd` so that peak-memory statistics are appended to
    `time_file`: GNU time on Linux (or gtime, if installed, on macOS),
    BSD time -l on macOS otherwise."""
    gnu_time = shutil.which("gtime") if is_macos else "/usr/bin/time"
    if gnu_time and not is_macos:
        return [gnu_time, "-v", "-a", "-o", str(time_file)] + cmd
    if gnu_time:  # gtime on macOS
        return [gnu_time, "-v", "-a", "-o", str(time_file)] + cmd
    if is_macos:  # BSD time: no -a/-o, stats go to stderr (captured by caller)
        return ["/usr/bin/time", "-l"] + cmd
    return cmd


# ------------------------------
#   Command and build helpers
# ------------------------------

def run_cmd(cmd, cwd=None, append_to=None):
    print(f"[RUN] {' '.join(cmd)}")
    if append_to:
        with open(append_to, "a") as f:
            subprocess.run(cmd, cwd=cwd, stdout=f, stderr=f, check=True)
    else:
        subprocess.run(cmd, cwd=cwd, check=True)


def build_project(max_k63: bool):
    """Run cmake + make in the current directory (the build directory,
    which can be anywhere) with max_k63 = True/False."""
    repo_dir = Path(__file__).resolve().parent.parent
    flag = "On" if max_k63 else "Off"
    print(f"\n=== Building SSHASH (MAX_KMER_LENGTH_63={flag}) ===\n")
    run_cmd([
        "cmake", str(repo_dir),
        "-DCMAKE_BUILD_TYPE=Release",
        f"-DCMAKE_CXX_COMPILER={cxx_compiler()}",
        "-DSSHASH_USE_ARCH_NATIVE=On",
        "-DSSHASH_USE_SANITIZERS=Off",
        f"-DSSHASH_USE_MAX_KMER_LENGTH_63={flag}"
    ])
    run_cmd(["make", "-j"])
