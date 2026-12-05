#!/usr/bin/env bash
# Deviations for the 147 BLUEPRINT samples with both implementations, on the
# same converted inputs (scripts/convert_blueprint.sh), for the two motif sets
# of the paper's Figure 2:
#
#   genome  jaspar2020 binding sites and GC tables, no enhancer
#   distal  the same binding sites, the jaspar2020_distal GC tables, and the
#           distal regions recovered in docs/data/distal_regions_recovered.tsv.gz
#
#   scripts/run_blueprint.sh <bed_dir> <ann_genome> <ann_distal> <rds_dir> <out_dir>
#
# * Rust: every sample, BATCH samples per invocation. A run keeps every
#   methylome it was given, so batches bound memory (about 2 GB per sample on
#   top of the streamed annotation) while reading the annotation once per batch.
# * R: methylTFR 0.99.9 on R_SAMPLES only, one per major lineage, run alongside
#   Rust. A whole-genome sample takes R about 40 min and 15 GB, so all 147 would
#   take days; the subset is the same-input parity check, and the authors' own
#   published R matrices stand in for the rest.
#
# cov_threshold = 1, as in the authors' 02_run_mTFR_blueprint.R. Finished
# outputs are skipped, so the script is resumable.
set -euo pipefail

bed=${1:?usage: run_blueprint.sh <bed_dir> <ann_genome> <ann_distal> <rds_dir> <out_dir>}
ann_genome=${2:?}
ann_distal=${3:?}
rds=${4:?}
out=${5:?}
BATCH=${BATCH:-4}
# Point RSCRIPT at the pinned reference environment (docs/reference-version.md).
RSCRIPT=${RSCRIPT:-Rscript}
R_SAMPLES=${R_SAMPLES:-"Mono_VB_C000S5A1bs Neut_band_BM_S00JGXA1 Bcell_naive_CB_C003K951 TCD8_VB_C00256A1bs"}
here="$(cd "$(dirname "$0")/.." && pwd)"
bin="$here/target/release/methyltfr"
distal="$here/docs/data/distal_regions_recovered.tsv.gz"
distal_plain="$out/distal_regions.tsv"
mkdir -p "$out"/{rust,r}/{genome,distal}
zcat "$distal" > "$distal_plain"

want=$(tail -n +2 "$here/docs/data/blueprint_manifest.tsv" | cut -f1 | sort -u | wc -l)
have=$(ls "$bed"/*.bed.gz 2>/dev/null | wc -l)
if (( have < want )); then
    echo "only $have of $want samples converted; run convert_blueprint.sh first" >&2
    exit 1
fi
mapfile -t samples < <(ls "$bed"/*.bed.gz | sort)

run_r() {
    for set in genome distal; do
        for s in $R_SAMPLES; do
            dst="$out/r/$set/$s.csv"
            [[ -f $dst ]] && continue
            if [[ $set == distal ]]; then
                export METHYLTFR_GCFREQ=jaspar2020_distal_motif_gcfreq.rds
                export METHYLTFR_ENHANCER=$distal_plain
            else
                unset METHYLTFR_GCFREQ METHYLTFR_ENHANCER
            fi
            METHYLTFR_COV=1 /usr/bin/time -v "${RSCRIPT:-Rscript}" "$here/scripts/bench_real_r.R" \
                "$rds" "$bed/$s.bed.gz" "$dst" all > "$dst.part" 2> "$dst.log"
            mv "$dst.part" "$dst"
        done
    done
}
run_r &
r_pid=$!

for set in genome distal; do
    if [[ $set == distal ]]; then
        ann=$ann_distal
        extra=(--enhancer "$distal")
    else
        ann=$ann_genome
        extra=()
    fi
    for ((i = 0; i < ${#samples[@]}; i += BATCH)); do
        dst=$(printf "%s/rust/%s/batch_%03d.csv" "$out" "$set" $((i / BATCH)))
        [[ -f $dst ]] && continue
        /usr/bin/time -v "$bin" run --format encode --annotation "$ann" "${extra[@]}" \
            -o "$dst.part" "${samples[@]:i:BATCH}" 2> "$dst.log"
        mv "$dst.part" "$dst"
    done
    echo "rust $set: $(ls "$out"/rust/$set/batch_*.csv | wc -l) batches"
done

wait "$r_pid"
echo "r: $(ls "$out"/r/*/*.csv | wc -l) runs"
