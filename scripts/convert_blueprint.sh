#!/usr/bin/env bash
# Convert every downloaded BLUEPRINT sample to bedMethyl, named after the
# column it has in the authors' deviation matrix (e.g. Mono_VB_S01B9YA1.bed.gz).
# Samples whose two bigWigs are not both present yet, or whose output already
# exists, are skipped, so this can be rerun while the download continues.
#
#   scripts/convert_blueprint.sh <bw_dir> <out_dir> [jobs]
set -euo pipefail

bw=${1:?usage: convert_blueprint.sh <bw_dir> <out_dir> [jobs]}
out=${2:?usage: convert_blueprint.sh <bw_dir> <out_dir> [jobs]}
jobs=${3:-8}
here="$(cd "$(dirname "$0")" && pwd)"
manifest="$here/../docs/data/blueprint_manifest.tsv"
mkdir -p "$out"

convert() {
    local column=$1 call=$2 cov=$3 bw=$4 out=$5 here=$6
    local dst="$out/${column%.bed}.bed.gz"
    [[ -f $dst ]] && return 0
    [[ -f $bw/$call && -f $bw/$cov ]] || { echo "pending: $column" >&2; return 0; }
    python "$here/blueprint_to_bedmethyl.py" "$bw/$call" "$bw/$cov" |
        gzip -1 > "$dst.part" && mv "$dst.part" "$dst"
}
export -f convert

# One line per sample: column, call file, coverage file.
tail -n +2 "$manifest" |
    awk -F'\t' '{f=$6; sub(/.*\//, "", f); k[$1, $5] = f; c[$1] = 1}
        END {for (s in c) print s, k[s, "call"], k[s, "cov"]}' |
    xargs -P "$jobs" -L 1 bash -c 'convert "$0" "$1" "$2" "'"$bw"'" "'"$out"'" "'"$here"'"'

echo "converted: $(ls "$out"/*.bed.gz | wc -l) samples in $out"
