#!/usr/bin/env bash
# reproduce_benchmarks.sh -- every benchmark number in the README, from one command.
#
#   usage: scripts/reproduce_benchmarks.sh <work_dir> [real_data_dir real_annotation_dir]
#
# Writes docs/data/bench_small.tsv, bench_scaling.tsv and, when the real-data
# arguments are given, bench_real.tsv and bench_real_parity.tsv, then redraws the
# README figures from them. Run on an otherwise idle machine. Needs R with
# methylTFR 0.99.9 (METHYTFR_R, see scripts/run_benchmarks.sh). The synthetic part
# takes about an hour; the real-data part about two, nearly all of it R.
#
# The real methylomes are the ENCODE files listed in
# docs/data/realdata_manifest_extra.tsv; the annotation is exported once with
# scripts/export_real_annotation.R.
set -euo pipefail

WORK=${1:?usage: reproduce_benchmarks.sh <work_dir> [real_data_dir real_annotation_dir]}
REAL_DATA=${2:-}
REAL_ANNOTATION=${3:-}
REPO=$(cd "$(dirname "$0")/.." && pwd)
DATA="$REPO/docs/data"
cd "$REPO"
mkdir -p "$WORK"

cargo build --release --example gen_synthetic
GEN="$REPO/target/release/examples/gen_synthetic"
[ -d "$WORK/small" ] || "$GEN" --out "$WORK/small" --sites 2000000 --windows 550000 --motifs 50 --tfbs 250000
[ -d "$WORK/full" ] || "$GEN" --out "$WORK/full"

# Small dataset: R and Rust on 8 threads, then Rust on 1 thread.
METHYTFR_THREADS=8 scripts/run_benchmarks.sh "$WORK/small" "$WORK/out8" 3
METHYTFR_THREADS=1 scripts/run_benchmarks.sh "$WORK/small" "$WORK/out1" 3
{ cat "$WORK/out8/runs.tsv"; awk -F'\t' '$1 == "rust"' "$WORK/out1/runs.tsv"; } >"$DATA/bench_small.tsv"

# Thread scaling on the genome-scale dataset.
scripts/bench_scaling.sh "$WORK/full" "$DATA/bench_scaling.tsv" 3

if [ -n "$REAL_DATA" ] && [ -n "$REAL_ANNOTATION" ]; then
    scripts/bench_real_all.sh "$REAL_DATA" "$REAL_ANNOTATION" "$WORK/real" 3
    cp "$WORK/real/bench_real.tsv" "$WORK/real/bench_real_parity.tsv" "$DATA/"
fi

python3 scripts/plot_readme_figures.py
