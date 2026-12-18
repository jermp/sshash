#!/bin/bash
# Data collection for the optimality table (planned addition (ii) of the
# experiments section): for each batched engine, the lines-per-query mu and
# the measured ns per query, to set against the model bound mu * T/F
# (T/F from tab:machines: 5.8 ns on the Xeon).
#
# Usage, from a cmake build directory of the sshash repository on vignole
# (branch batched-queries):
#
#     CORE=0 ../script/bench_optimality.sh
#
# A k=63 index needs a binary built with SSHASH_USE_MAX_KMER_LENGTH_63=On,
# so the script rebuilds the binary in place before each k block, with the
# same cmake flags as script/common.py (and rebuilds for k=31 at the end,
# leaving the build directory as the other scripts expect it). Set
# NOREBUILD=1 to skip every rebuild and use the current binary as is
# (then run one k per invocation, with the matching binary).
#
# For each k and collection it runs, pinned to CORE with huge pages:
#   1. sshash bench, plain                -> ns/query of all four lookup cells
#   2. sshash bench, SSHASH_TIMINGS=1     -> per-stage step counts of the two
#      batched lookup engines (the positive engine's table prints first, the
#      negative's second: each bench block builds its own engine instance)
#   3. sshash query --batched --in-memory on the first MAX_READS reads of the
#      high-hit set, plain                -> ns/kmer of batched streaming
#   4. the same with SSHASH_TIMINGS=1    -> the streaming engine's step table
# and, with PERF=1 and a working `perf`, repeats 3 under
#   perf stat -e cache-misses,cycles,instructions   (cross-check of mu).
#
# mu is NOT computed here; it is derived from the step tables when writing
# the paper table, with the mapping stated there. The intended mapping:
# every "walk: ..." bin is one prefetched random line per step ("one bounded
# step, one prefetch per step"), while the front-end / scan / extend /
# enqueue / sweep-overhead bins are compute and touch no new DRAM line.
# Timed runs pay two TSC reads per step, so ns figures come from the PLAIN
# runs only (they also cross-check tab:benchmark / tab:lookups).
#
# Variables: COLLECTIONS (default "human", the deep dive; set "cod kestrel
# human ncbi-virus se hprc" for all), KS (default "31 63"), CORE (default 0),
# MAX_READS (default 1000000), PERF (default 0), NOREBUILD (default 0),
# INDEXDIR (default /mnt/hd2/pibiri/DNA/sshash-indexes-phastr),
# QUERIES (default /mnt/hd2/pibiri/DNA/queries), BIN (default ./sshash).
# Output: results-optimality-<date-time>/ in the current directory; push it
# to the paper repository.

set -euo pipefail

COLLECTIONS=${COLLECTIONS:-human}
KS=${KS:-31 63}
CORE=${CORE:-0}
MAX_READS=${MAX_READS:-1000000}
PERF=${PERF:-0}
NOREBUILD=${NOREBUILD:-0}
INDEXDIR=${INDEXDIR:-/mnt/hd2/pibiri/DNA/sshash-indexes-phastr}
QUERIES=${QUERIES:-/mnt/hd2/pibiri/DNA/queries}
BIN=${BIN:-./sshash}

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
REPO_DIR=$(dirname "$SCRIPT_DIR")

# Same compiler choice as script/common.py.
if [ -z "${CXX:-}" ] && [ -x /usr/bin/g++ ]; then CXX=/usr/bin/g++; fi
CXX=${CXX:-c++}

# rebuild <On|Off>: cmake + make in the current directory with
# SSHASH_USE_MAX_KMER_LENGTH_63 set as given (the flags of common.py).
rebuild() {
    [ "$NOREBUILD" = 1 ] && return 0
    echo "=== rebuilding with MAX_KMER_LENGTH_63=$1 ($(date +%T))" | tee -a "$OUT/log.txt"
    cmake "$REPO_DIR" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_CXX_COMPILER="$CXX" \
        -DSSHASH_USE_ARCH_NATIVE=On \
        -DSSHASH_USE_SANITIZERS=Off \
        -DSSHASH_USE_MAX_KMER_LENGTH_63="$1" >> "$OUT/build.txt" 2>&1
    make -j >> "$OUT/build.txt" 2>&1
}

# High-hit read set per collection (script/common.py queries_high_hit).
high_of() {
    case "$1" in
        cod)        echo "SRR12858649";;
        kestrel)    echo "SRR11449743_1";;
        human|hprc) echo "SRR5833294";;
        ncbi-virus) echo "ncbi-queries";;
        se)         echo "SRR27871075_1";;
        *)          echo "";;
    esac
}

PERFCMD=()
if [ "$PERF" = 1 ]; then
    if perf stat -e cache-misses true >/dev/null 2>&1; then
        PERFCMD=(perf stat -e cache-misses,cycles,instructions)
    else
        echo "WARNING: PERF=1 but 'perf stat' not usable here; skipping perf runs" >&2
    fi
fi

[ "$NOREBUILD" = 1 ] && { [ -x "$BIN" ] || { echo "no $BIN: run from a cmake build directory of sshash" >&2; exit 1; }; }
[ -f CMakeCache.txt ] || [ "$NOREBUILD" = 1 ] || { echo "no CMakeCache.txt here: run from a cmake build directory of sshash" >&2; exit 1; }

OUT=results-optimality-$(date +%Y-%m-%d_%H%M%S)
mkdir -p "$OUT"
{
    echo "host: $(hostname), start: $(date), core: $CORE"
    echo "binary: $BIN ($(git -C "$REPO_DIR" rev-parse --short HEAD 2>/dev/null || echo '?'))"
    echo "collections: $COLLECTIONS; ks: $KS; max_reads: $MAX_READS; perf: $PERF; norebuild: $NOREBUILD"
} | tee "$OUT/log.txt"

for k in $KS; do
    if [ "$k" = 63 ]; then rebuild On; else rebuild Off; fi
    for c in $COLLECTIONS; do
        idx=$INDEXDIR/$c.k$k.sshash
        [ -s "$idx" ] || { echo "missing $idx, skipping $c k=$k" | tee -a "$OUT/log.txt"; continue; }
        reads=$QUERIES/$(high_of "$c").fastq.gz
        [ -s "$reads" ] || { echo "missing $reads, skipping $c k=$k" | tee -a "$OUT/log.txt"; continue; }
        tag=${c}_k${k}

        echo "=== $tag: bench, plain ($(date +%T))" | tee -a "$OUT/log.txt"
        taskset -c "$CORE" "$BIN" bench -i "$idx" --hugepages \
            > "$OUT/$tag.bench.txt" 2>&1

        echo "=== $tag: bench, SSHASH_TIMINGS=1 ($(date +%T))" | tee -a "$OUT/log.txt"
        SSHASH_TIMINGS=1 taskset -c "$CORE" "$BIN" bench -i "$idx" --hugepages \
            > "$OUT/$tag.bench.timings.txt" 2>&1

        echo "=== $tag: streaming batched, plain ($(date +%T))" | tee -a "$OUT/log.txt"
        taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
            --in-memory --max-reads "$MAX_READS" --batched --hugepages \
            > "$OUT/$tag.stream.txt" 2>&1

        echo "=== $tag: streaming batched, SSHASH_TIMINGS=1 ($(date +%T))" | tee -a "$OUT/log.txt"
        SSHASH_TIMINGS=1 taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
            --in-memory --max-reads "$MAX_READS" --batched --hugepages \
            > "$OUT/$tag.stream.timings.txt" 2>&1

        if [ ${#PERFCMD[@]} -gt 0 ]; then
            echo "=== $tag: streaming batched, perf stat ($(date +%T))" | tee -a "$OUT/log.txt"
            "${PERFCMD[@]}" taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
                --in-memory --max-reads "$MAX_READS" --batched --hugepages \
                > "$OUT/$tag.stream.perf.txt" 2>&1
        fi
    done
done

# Leave the build directory in its usual (k=31) state, as bench.py does.
case " $KS " in *" 63 "*) rebuild Off;; esac

# Compact summary: the ns figures of the plain runs and every step table.
{
    for f in "$OUT"/*_k*.bench.txt; do
        [ -e "$f" ] || continue
        echo "--- ${f##*/}"
        grep -E "avg_nanosec_per_kmer" "$f" || true
    done
    for f in "$OUT"/*.stream.txt; do
        [ -e "$f" ] || continue
        echo "--- ${f##*/}"
        grep -E "ns/kmer|num_kmers|num_positive" "$f" || true
    done
    for f in "$OUT"/*.timings.txt; do
        [ -e "$f" ] || continue
        echo "--- ${f##*/}"
        grep -E "timings|steps = |total accounted" "$f" || true
    done
} > "$OUT/summary.txt"

echo "done; results in $OUT (push this folder to the paper repository)" | tee -a "$OUT/log.txt"
