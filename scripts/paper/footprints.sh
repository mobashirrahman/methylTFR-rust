#!/usr/bin/env bash
# Inputs for the footprint panels (Figure 2E, Supplementary Figure 2E/F).
#
#   footprints.sh <groups_dir> <ann_distal> <cache_rds> <rust_csv>
#
# * <cache_rds>: the five merged group methylomes as a named list of GRanges,
#   read with methylTFR::read_methylome(), which is what the authors' scripts
#   find in analysis.dir/debug/msites_merged_celltype5G_RnBeads_230826.rds.
#   The R implementation computes its footprints from these in-script.
# * <rust_csv>: `methyltfr footprint` on the same five files, with the distal
#   GC tables and the recovered distal regions, for the motifs the panels
#   draw. scripts/paper/shim.R serves these to the Rust run's scripts.
set -euo pipefail

groups=${1:?usage: footprints.sh <groups_dir> <ann_distal> <cache_rds> <rust_csv>}
ann=${2:?}
cache=${3:?}
csv=${4:?}
MOTIFS=${MOTIFS:-"CEBPB SPI1 FOSL1::JUND BATF PAX1"}
here="$(cd "$(dirname "$0")/../.." && pwd)"
files=("$groups"/{Monocytes,Granulocytes,Bcell_mem,Bcell_naive,Tcell}.bed.gz)

if [[ ! -f $cache ]]; then
    mkdir -p "$(dirname "$cache")"
    Rscript -e '
        suppressMessages(library(methylTFR))
        a <- commandArgs(TRUE)
        files <- a[-1]
        x <- lapply(files, read_methylome, type = "encode", cov_threshold = 1)
        names(x) <- sub(".bed.gz", "", basename(files), fixed = TRUE)
        saveRDS(x, a[[1]])
    ' "$cache" "${files[@]}"
fi

if [[ ! -f $csv ]]; then
    args=()
    for m in $MOTIFS; do args+=(--motif "$m"); done
    "$here/target/release/methyltfr" footprint --format encode --annotation "$ann" \
        --enhancer "$here/docs/data/distal_regions_recovered.tsv.gz" \
        "${args[@]}" -o "$csv" "${files[@]}"
fi
