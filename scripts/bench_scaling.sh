#!/usr/bin/env bash
# bench_scaling.sh -- thread scaling for the Rust CLI, one row per run.
#
#   usage: scripts/bench_scaling.sh <data_dir> <out_tsv> [repeats]
#
# Builds the release binary, then runs the same Rust command as
# scripts/run_benchmarks.sh for thread counts 1, 2, 4, 8 and 16. Each run is
# timed with /usr/bin/time -v, which reports the kernel's own wall clock and
# high-water mark for RSS rather than anything sampled. Every run appends one
# row to <out_tsv>: label, threads, run, wall_s, peak_rss_kb. The header line is
# written first.

set -euo pipefail

DATA_DIR=${1:?usage: bench_scaling.sh <data_dir> <out_tsv> [repeats]}
OUT_TSV=${2:?usage: bench_scaling.sh <data_dir> <out_tsv> [repeats]}
REPEATS=${3:-3}

REPO=$(cd "$(dirname "$0")/.." && pwd)
BIN="$REPO/target/release/methyltfr"
mkdir -p "$(dirname "$OUT_TSV")"

TMP_TIME=$(mktemp)
trap 'rm -f "$TMP_TIME"' EXIT

wall_seconds() {
    awk -F': ' '/Elapsed \(wall clock\) time/ {print $2}' "$1" | awk -F: '{
        s = $NF
        for (i = 1; i < NF; i++) s = s + 60 * $i
        print s
    }'
}

peak_rss_kb() {
    awk -F': ' '/Maximum resident set size/ {print $2}' "$1"
}

cargo build --release --manifest-path "$REPO/Cargo.toml"

printf 'label\tthreads\trun\twall_s\tpeak_rss_kb\n' >"$OUT_TSV"

for threads in 1 2 4 8 16; do
    for run in $(seq 1 "$REPEATS"); do
        RAYON_NUM_THREADS=$threads /usr/bin/time -v -o "$TMP_TIME" \
            "$BIN" run \
            --format bismarkcov \
            --annotation "$DATA_DIR/annotation" \
            "$DATA_DIR/sample0.bismarkCov" >/dev/null
        printf 'rust\t%s\t%s\t%s\t%s\n' "$threads" "$run" \
            "$(wall_seconds "$TMP_TIME")" \
            "$(peak_rss_kb "$TMP_TIME")" >>"$OUT_TSV"
    done
done
