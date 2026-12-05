#!/usr/bin/env bash
# Run one of the authors' figure scripts against a staged implementation.
#
#   run_author_script.sh <manuscript_repo> <script> <impl_dir>
#
# <impl_dir> holds analysis/ (scripts/paper/stage_analysis.R) and receives
# github/{figures,tables}. The script is copied and only its cluster paths
# are rewritten:
#
#   analysis.dir  -> <impl_dir>/analysis
#   github.dir    -> <impl_dir>/github
#   distal.file   -> $PAPER_DISTAL_RDS
#   library(methylTFRAnnotationHg38) -> scripts/paper/shim.R
#   script 03: load.rnb.set() + meth(type = distal/tiling1kb)
#              -> paper_region_matrix() from $PAPER_REGIONS_DIR
#
# Everything else -- the statistics, the seeds, the plots -- runs unchanged.
set -euo pipefail

repo=${1:?usage: run_author_script.sh <manuscript_repo> <script> <impl_dir>}
script=${2:?}
impl=$(cd "${3:?}" && pwd)
here="$(cd "$(dirname "$0")" && pwd)"
mkdir -p "$impl/github" "$impl/scripts" "$impl/logs"

name=$(basename "$script")
dst="$impl/scripts/$name"
perl -0pe '
    s/^analysis\.dir <- .*$/analysis.dir <- Sys.getenv("PAPER_ANALYSIS_DIR")/m;
    s/^github\.dir <- .*$/github.dir <- Sys.getenv("PAPER_GITHUB_DIR")/m;
    s/^distal\.file <- .*$/distal.file <- Sys.getenv("PAPER_DISTAL_RDS")/m;
    s/^\s*library\(methylTFRAnnotationHg38\)\n//m;
    s/^(\}\)\n)/$1source(Sys.getenv("PAPER_SHIM"))\n/m;
    s/log_info\("Loading RnBeads object from ", rnb\.set\.path\)\nrnbeads <- load\.rnb\.set.*?\ntiling <- meth\(rnbeads, type = "tiling1kb"\)\n/distal <- paper_region_matrix("distal")\ntiling <- paper_region_matrix("tiling1kb")\n/s;
' "$repo/src/blueprint/$name" > "$dst"

# Script 06 also saves the full Z-score matrix behind each heatmap, so the
# two runs can be drawn in one shared row and column order
# (scripts/paper/aligned_heatmaps.R). The script's own output is unchanged.
if [[ $name == 06_* ]]; then
    perl -0pi -e '
        s/(\n  top <- head\(sig, top\.n\)\n)/$1  saveRDS(list(z = zscores, cell_types = cell_types, top = top\$motifs),\n    file.path(table.dir, paste0("heatmap_z_", motifSet, ".rds")))\n/ or die "heatmap z";
    ' "$dst"
fi

# PAPER_SKIP_TILING_RF=1: script 03 keeps the tiling1kb PCA plot but leaves it
# out of the Random Forest, whose uncentred PCA of 2.2M regions needs > 31 GB.
# The tiling matrix is a methylation baseline, the same for both runs.
if [[ $name == 03_* && ${PAPER_SKIP_TILING_RF:-0} == 1 ]]; then
    perl -0pi -e '
        s/(\n# The Random Forest runs on the uncentred PCA)/\nstability.reps <- setdiff(stability.reps, "Tiling1kb")\n$1/ or die "tiling 1";
    ' "$dst"
fi

# PAPER_SKIP_ALTIUS=1: script 09 without its Altius panels (G, H), for runs
# that have no Altius deviations. The figure keeps rows A-F.
if [[ $name == 09_* && ${PAPER_SKIP_ALTIUS:-0} == 1 ]]; then
    perl -0pi -e '
        s/c\(dev\.file\.distal, dev\.file\.genome, dev\.file\.altius\)/c(dev.file.distal, dev.file.genome)/ or die "altius 1";
        s/(genome = readRDS\(dev\.file\.genome\)),\n\s*altius = readRDS\(dev\.file\.altius\)/$1/ or die "altius 2";
        s/p_i <- build_pca\(pca\.panelI, "I"\).*?\n\n/p_i <- NULL\n\n/s or die "altius 3";
        s/tf_bindsites_altius <- getTFbindsites.*?\n\}\n/\n/s or die "altius 4";
        s/msites_altius <- msites5.*?\n\}\)\)\n/p_j <- list()\n/s or die "altius 5";
        s/ \|\| length\(p_j\) == 0// or die "altius 6";
        s/p_j\[\[1\]\] <- .*?\n// or die "altius 7";
        s/row4 <- wrap_plots\(.*?\n//  or die "altius 8";
        s/wrap_plots\(row1, row2, row3, row4,\n(\s*)ncol = 1, heights = c\(1\.5, 1\.15, 1\.15, 1\.5\)/wrap_plots(row1, row2, row3,\n$1ncol = 1, heights = c(1.5, 1.15, 1.15)/ or die "altius 9";
        s/^fig\.height <- 24$/fig.height <- 18/m or die "altius 10";
    ' "$dst"
fi

grep -q 'source(Sys.getenv("PAPER_SHIM"))' "$dst" || { echo "shim not inserted in $name" >&2; exit 1; }
if grep -qE '/icbb|/scratch/icbb' "$dst"; then
    echo "unrewritten cluster path left in $name:" >&2
    grep -nE '/icbb|/scratch/icbb' "$dst" >&2
    exit 1
fi

export PAPER_ANALYSIS_DIR="$impl/analysis/"
export PAPER_GITHUB_DIR="$impl/github/"
export PAPER_SHIM="$here/shim.R"
cd "$impl"
Rscript "$dst" > "$impl/logs/${name%.R}.log" 2>&1
