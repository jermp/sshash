#!/usr/bin/env bash
#
# Run the full experimental pipeline: build all indexes, then the
# random-lookup benchmarks (serial + batched), then the streaming-query
# benchmarks (serial + batched), for k=31 and k=63.
#
#   Usage: run_experiments.sh <log_label> <datasets_dir> <index_dir> <queries_dir> [tmp_dir] [build_dir]
#
#   <log_label>    label for the results directory (results-<log_label>)
#   <datasets_dir> directory with <dataset>.k{31,63}.eulertigs.fa.gz files
#   <index_dir>    directory where the .sshash indexes are written/read
#   <queries_dir>  directory with the <dataset>-queries.mixed.fastq.gz files
#   [tmp_dir]      temporary directory for index construction
#                  (default: <datasets_dir>/tmp_dir)
#   [build_dir]    cmake build directory (default: <repo>/build-experiments)
#
# Works on Linux/x86_64 and macOS/arm64 (Apple silicon); see script/common.py
# for the environment variables that override compiler, threads, RAM budget,
# and huge pages. Results land in <build_dir>/results-<log_label>/.

set -euo pipefail

if [ "$#" -lt 4 ]; then
    grep '^#   ' "$0" | sed 's/^#   //'
    exit 1
fi

log_label=$1
datasets_dir=$(cd "$2" && pwd)
index_dir=$3
queries_dir=$(cd "$4" && pwd)
tmp_dir=${5:-}

script_dir=$(cd "$(dirname "$0")" && pwd)
repo_dir=$(dirname "$script_dir")
build_dir=${6:-"$repo_dir/build-experiments"}

mkdir -p "$index_dir"
index_dir=$(cd "$index_dir" && pwd)
if [ -n "$tmp_dir" ]; then
    mkdir -p "$tmp_dir"
    tmp_dir=$(cd "$tmp_dir" && pwd)
fi
mkdir -p "$build_dir"
cd "$build_dir"

echo "=== 1/3: building indexes ==="
python3 "$script_dir/build.py" "$log_label" "$datasets_dir" "$index_dir" ${tmp_dir:+"$tmp_dir"}

echo "=== 2/3: random-lookup benchmarks (serial + batched) ==="
python3 "$script_dir/bench.py" "$log_label" "$index_dir"

echo "=== 3/3: streaming-query benchmarks (serial + batched) ==="
python3 "$script_dir/streaming_queries.py" "$log_label" "$index_dir" "$queries_dir"

echo
echo "All experiments completed. Results are in $build_dir/results-$log_label/"
