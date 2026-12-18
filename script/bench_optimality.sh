#!/bin/bash
# Data collection for the optimality table (planned addition (ii) of the
# experiments section): for each batched engine, the lines-per-query mu and
# the measured ns per query, to set against the model bound mu * T/F
# (T/F from tab:machines: 5.8 ns on the Xeon).
#
# Usage, from a cmake build directory of the sshash repository on vignole
# (branch batched-queries, Release build, ./sshash present):
#
#     CORE=0 ../script/bench_optimality.sh
#
# For each collection and k it runs, pinned to CORE with huge pages:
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
# MAX_READS (default 1000000), PERF (default 0),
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
INDEXDIR=${INDEXDIR:-/mnt/hd2/pibiri/DNA/sshash-indexes-phastr}
QUERIES=${QUERIES:-/mnt/hd2/pibiri/DNA/queries}
BIN=${BIN:-./sshash}

[ -x "$BIN" ] || { echo "no $BIN: run from a cmake build directory of sshash" >&2; exit 1; }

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

OUT=results-optimality-$(date +%Y-%m-%d_%H%M%S)
mkdir -p "$OUT"
{
    echo "host: $(hostname), start: $(date), core: $CORE"
    echo "binary: $BIN ($(git -C .. rev-parse --short HEAD 2>/dev/null || echo '?'))"
    echo "collections: $COLLECTIONS; ks: $KS; max_reads: $MAX_READS; perf: $PERF"
} | tee "$OUT/log.txt"

for c in $COLLECTIONS; do
    for k in $KS; do
        idx=$INDEXDIR/$c.k$k.sshash
        [ -s "$idx" ] || { echo "missing $idx, skipping $c k=$k" | tee -a "$OUT/log.txt"; continue; }
        reads=$QUERIES/$(high_of "$c").fastq.gz
        [ -s "$reads" ] || { echo "missing $reads, skipping $c k=$k" | tee -a "$OUT/log.txt"; continue; }
        tag=${c}_k${k}

        echo "=== $tag: bench, plain ($(date +%T))" | tee -a "$OUT/log.txt"
        taskset -c "$CORE" "$BIN" bench -i "$idx" --hugepages \
            > "$OUT/$tag.bench.txt" 2>&1

        echo "=== $tag: bench, SSHASH_TIMINGS=1" | tee -a "$OUT/log.txt"
        SSHASH_TIMINGS=1 taskset -c "$CORE" "$BIN" bench -i "$idx" --hugepages \
            > "$OUT/$tag.bench.timings.txt" 2>&1

        echo "=== $tag: streaming batched, plain" | tee -a "$OUT/log.txt"
        taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
            --in-memory --max-reads "$MAX_READS" --batched --hugepages \
            > "$OUT/$tag.stream.txt" 2>&1

        echo "=== $tag: streaming batched, SSHASH_TIMINGS=1" | tee -a "$OUT/log.txt"
        SSHASH_TIMINGS=1 taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
            --in-memory --max-reads "$MAX_READS" --batched --hugepages \
            > "$OUT/$tag.stream.timings.txt" 2>&1

        if [ ${#PERFCMD[@]} -gt 0 ]; then
            echo "=== $tag: streaming batched, perf stat" | tee -a "$OUT/log.txt"
            "${PERFCMD[@]}" taskset -c "$CORE" "$BIN" query -i "$idx" -q "$reads" \
                --in-memory --max-reads "$MAX_READS" --batched --hugepages \
                > "$OUT/$tag.stream.perf.txt" 2>&1
        fi
    done
done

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
