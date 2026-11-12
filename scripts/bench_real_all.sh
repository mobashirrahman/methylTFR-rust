#!/usr/bin/env bash
# bench_real_all.sh -- R-vs-Rust benchmark on the paper's other three ENCODE methylomes.
#
#   usage: scripts/bench_real_all.sh <data_dir> <annotation_dir> <out_dir> [rust_repeats=3]
#
# <data_dir>       holds the downloaded <accession>.bed.gz files next to the
#                  published annotation .rds objects (the R side reads the .rds).
# <annotation_dir> is the already-exported TSV annotation the Rust CLI reads.
# <out_dir>        receives the per-run CSVs, /usr/bin/time -v logs, and the two
#                  accumulating TSVs.
#
# The three files are the released GRCh38 bedMethyl ("methylation state at CpG")
# files for the paper's non-T-cell methylomes, from the same /dme bismark
# pipeline as ENCFF355UVU:
#
#   ENCFF279HCL  ENCSR890UQO  GM12878,     rep1_1
#   ENCFF451WIY  ENCSR017BUL  CD14+ mono,  rep1_4
#   ENCFF774VLD  ENCSR284TCU  B cell,      rep1_3
#
# The preprocessing and flags are exactly the T-cell run's:
#   --format encode --cov-threshold 5, Rust on RAYON_NUM_THREADS=16.
#
# All Rust runs happen before any R run, so an interrupted benchmark still has
# useful numbers. A (sample, label, run) whose row is already in bench_real.tsv
# is skipped, as is a sample already present in bench_real_parity.tsv.
#
# Two environment variables exist for the Rust-only smoke test:
#   BENCH_REAL_SAMPLES="ENCFF279HCL"  limit to a subset of accessions
#   BENCH_REAL_ONLY_RUST=1            skip the R half and parity

set -euo pipefail

DATA_DIR=${1:?usage: bench_real_all.sh <data_dir> <annotation_dir> <out_dir> [rust_repeats]}
ANNOTATION_DIR=${2:?usage: bench_real_all.sh <data_dir> <annotation_dir> <out_dir> [rust_repeats]}
OUT_DIR=${3:?usage: bench_real_all.sh <data_dir> <annotation_dir> <out_dir> [rust_repeats]}
RUST_REPEATS=${4:-3}

THREADS=16
ONLY_RUST=${BENCH_REAL_ONLY_RUST:-0}

REPO=$(cd "$(dirname "$0")/.." && pwd)
RUST_BIN="$REPO/target/release/methyltfr"
# Same Tier A interpreter as scripts/run_benchmarks.sh.
R_BIN=${METHYTFR_R:-/scratch/mdra00001/micromamba/envs/methyltfr-ref/bin/Rscript}
R_SCRIPT="$REPO/scripts/bench_real_r.R"

ALL_ACCESSIONS=(ENCFF279HCL ENCFF451WIY ENCFF774VLD)
if [[ -n "${BENCH_REAL_SAMPLES:-}" ]]; then
    read -r -a ACCESSIONS <<<"$BENCH_REAL_SAMPLES"
else
    ACCESSIONS=("${ALL_ACCESSIONS[@]}")
fi

[[ -d "$DATA_DIR" ]] || { echo "no such data_dir: $DATA_DIR" >&2; exit 1; }
[[ -f "$ANNOTATION_DIR/motifs.tsv" ]] || {
    echo "no exported annotation at $ANNOTATION_DIR/motifs.tsv" >&2
    exit 1
}
[[ -x "$RUST_BIN" ]] || { echo "no Rust release binary at $RUST_BIN" >&2; exit 1; }
[[ -f "$R_SCRIPT" ]] || { echo "no R benchmark script at $R_SCRIPT" >&2; exit 1; }

for acc in "${ACCESSIONS[@]}"; do
    case " ${ALL_ACCESSIONS[*]} " in
        *" $acc "*) ;;
        *) echo "unknown sample: $acc" >&2; exit 1 ;;
    esac
    [[ -s "$DATA_DIR/$acc.bed.gz" ]] || {
        echo "missing methylome: $DATA_DIR/$acc.bed.gz" >&2
        exit 1
    }
done
for rds in jaspar2020_motif_gcfreq.rds jaspar2020_tf_bindsites.rds genomewide_GC_hg38.rds; do
    [[ -s "$DATA_DIR/$rds" ]] || {
        echo "missing annotation .rds for the R side: $DATA_DIR/$rds" >&2
        exit 1
    }
done

mkdir -p "$OUT_DIR"
TSV="$OUT_DIR/bench_real.tsv"
PARITY="$OUT_DIR/bench_real_parity.tsv"
if [[ ! -s "$TSV" ]]; then
    printf 'sample\taccession\tlabel\tthreads\trun\twall_s\tpeak_rss_kb\n' >"$TSV"
fi
if [[ ! -s "$PARITY" ]]; then
    printf 'sample\taccession\tmotifs\tmax_abs_diff\n' >"$PARITY"
fi

row_exists() {
    # row_exists <sample> <label> <run>
    awk -F'\t' -v s="$1" -v l="$2" -v r="$3" '
        NR > 1 && $1 == s && $3 == l && $5 == r { found = 1; exit }
        END { exit !found }
    ' "$TSV"
}

parity_exists() {
    # parity_exists <sample> <accession>
    awk -F'\t' -v s="$1" -v a="$2" '
        NR > 1 && $1 == s && $2 == a { found = 1; exit }
        END { exit !found }
    ' "$PARITY"
}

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

run_rust() {
    # run_rust <accession> <run>
    local acc=$1 run=$2
    local sample="$acc.bed.gz"
    local csv="$OUT_DIR/$acc.rust.$run.csv"
    local time="$OUT_DIR/$acc.rust.$run.time"
    local log="$OUT_DIR/$acc.rust.$run.log"

    if row_exists "$sample" rust "$run"; then
        echo "skip rust $acc run $run (row already present)"
        return
    fi

    RAYON_NUM_THREADS=$THREADS /usr/bin/time -v -o "$time" \
        "$RUST_BIN" run --format encode --annotation "$ANNOTATION_DIR" \
        --cov-threshold 5 -o "$csv" "$DATA_DIR/$sample" >"$log" 2>&1

    printf '%s\t%s\trust\t%s\t%s\t%s\t%s\n' \
        "$sample" "$acc" "$THREADS" "$run" \
        "$(wall_seconds "$time")" "$(peak_rss_kb "$time")" >>"$TSV"
    echo "rust $acc run $run done"
}

run_r() {
    # run_r <accession>   (one run, label "r", run 1)
    local acc=$1
    local sample="$acc.bed.gz"
    local csv="$OUT_DIR/$acc.r.1.csv"
    local time="$OUT_DIR/$acc.r.1.time"
    local log="$OUT_DIR/$acc.r.1.log"

    if row_exists "$sample" r 1; then
        echo "skip r $acc (row already present)"
        return
    fi

    # bench_real_r.R writes its CSV to stdout and its per-motif timings to
    # <out_csv>.timings.tsv, so pass both the same path.
    /usr/bin/time -v -o "$time" \
        "$R_BIN" "$R_SCRIPT" "$DATA_DIR" "$DATA_DIR/$sample" "$csv" all \
        >"$csv" 2>"$log"

    printf '%s\t%s\tr\t1\t1\t%s\t%s\n' \
        "$sample" "$acc" \
        "$(wall_seconds "$time")" "$(peak_rss_kb "$time")" >>"$TSV"
    echo "r $acc done"
}

compare_and_append() {
    # Same statistic as scripts/realdata_report.py: per motif, the larger of
    # |deviation difference| and |expected_deviation difference|, then the max.
    local acc=$1
    local sample="$acc.bed.gz"
    local rust_csv="$OUT_DIR/$acc.rust.1.csv"
    local r_csv="$OUT_DIR/$acc.r.1.csv"

    if parity_exists "$sample" "$acc"; then
        echo "skip parity $acc (row already present)"
        return
    fi
    [[ -s "$rust_csv" ]] || { echo "missing Rust output: $rust_csv" >&2; exit 1; }
    [[ -s "$r_csv" ]] || { echo "missing R output: $r_csv" >&2; exit 1; }

    local stats
    stats=$(python3 - "$rust_csv" "$r_csv" <<'PY'
import csv
import sys

def read(path):
    with open(path, newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))

rust = read(sys.argv[1])
r = read(sys.argv[2])
if [x["motif"] for x in rust] != [x["motif"] for x in r]:
    raise SystemExit("motif order differs between the two outputs")
if len(rust) == 0:
    raise SystemExit("no motifs in the outputs")

worst = 0.0
for a, b in zip(rust, r):
    d = abs(float(a["deviation"]) - float(b["deviation"]))
    e = abs(float(a["expected_deviation"]) - float(b["expected_deviation"]))
    worst = max(worst, d, e)
print(f"{len(rust)}\t{worst:.6e}")
PY
)
    printf '%s\t%s\t%s\n' "$sample" "$acc" "$stats" >>"$PARITY"
    echo "parity $acc: $stats"
}

echo "data:       $DATA_DIR"
echo "annotation: $ANNOTATION_DIR"
echo "out:        $OUT_DIR"
echo "samples:    ${ACCESSIONS[*]}"
echo "threads:    $THREADS"
echo "repeats:    $RUST_REPEATS"
echo

cargo build --release --manifest-path "$REPO/Cargo.toml"

echo "--- Rust"
for acc in "${ACCESSIONS[@]}"; do
    for run in $(seq 1 "$RUST_REPEATS"); do
        run_rust "$acc" "$run"
    done
done

if [[ "$ONLY_RUST" == 1 ]]; then
    echo "--- skipping R half and parity (BENCH_REAL_ONLY_RUST=1)"
    exit 0
fi

echo "--- R"
for acc in "${ACCESSIONS[@]}"; do
    run_r "$acc"
done

echo "--- parity"
for acc in "${ACCESSIONS[@]}"; do
    compare_and_append "$acc"
done
