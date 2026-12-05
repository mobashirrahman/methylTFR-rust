#!/usr/bin/env bash
# The BLUEPRINT part of the paper reproduction (Figure 2, Supplementary
# Figures 1-2), end to end. Every step is resumable.
#
#   scripts/reproduce_blueprint.sh <work_dir> <ann_genome> <ann_distal> <rds_dir>
#
# <ann_genome>  the exported jaspar2020 annotation (scripts/export_real_annotation.R)
# <ann_distal>  the same with the jaspar2020_distal GC tables
# <rds_dir>     the Zenodo 22206980 .rds files, for the R side
#
# Run inside an environment with python (numpy, pandas, pyBigWig) and R with
# methylTFR 0.99.9 (docs/reference-version.md).
set -euo pipefail

work=${1:?usage: reproduce_blueprint.sh <work_dir> <ann_genome> <ann_distal> <rds_dir>}
ann_genome=${2:?}
ann_distal=${3:?}
rds=${4:?}
here="$(cd "$(dirname "$0")" && pwd)"
manifest="$here/../docs/data/blueprint_manifest.tsv"
distal="$here/../docs/data/distal_regions_recovered.tsv.gz"

# 1. 294 bigWigs, md5-checked (37.5 GB).
"$here/fetch_blueprint.sh" "$work/bw" 6

# 2. bedMethyl per sample, named after the authors' matrix columns.
"$here/convert_blueprint.sh" "$work/bw" "$work/bed" 8

# 3. Inputs that do not depend on methylTFR: the five merged cell-type groups
#    for the footprints, and the 1 kb tiling and distal region matrices for
#    the non-methylTFR representations of Figure 2B/2C.
mkdir -p "$work/groups" "$work/regions"
pids=()
[[ -f $work/groups/Tcell.bed.gz ]] ||
    { python "$here/merge_blueprint_groups.py" "$manifest" "$work/bed" "$work/groups" \
        > "$work/groups/merge.log" 2>&1 & pids+=($!); }
[[ -f $work/regions/tiling1kb.bin ]] ||
    { python "$here/blueprint_region_means.py" "$manifest" "$work/bed" \
        "$work/regions/tiling1kb" tiling1kb > "$work/regions/tiling1kb.log" 2>&1 & pids+=($!); }
if [[ ! -f $work/regions/distal.bin ]]; then
    zcat "$distal" | tail -n +2 | awk -v OFS='\t' '{print $1, $2 - 1, $3}' \
        > "$work/regions/distal.bed"
    python "$here/blueprint_region_means.py" "$manifest" "$work/bed" \
        "$work/regions/distal" "$work/regions/distal.bed" > "$work/regions/distal.log" 2>&1 &
    pids+=($!)
fi
for p in "${pids[@]}"; do wait "$p"; done

# 4. Deviations: Rust on all 147 samples, R on a lineage subset, both motif sets.
"$here/run_blueprint.sh" "$work/bed" "$ann_genome" "$ann_distal" "$rds" "$work/runs"
