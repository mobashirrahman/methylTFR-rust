#!/usr/bin/env bash
# Download the 147 healthy BLUEPRINT WGBS samples used in the methylTFR paper
# (Figure 2, Supplementary Figures 1-2): one CpG methylation bigWig and one
# coverage bigWig per sample, listed in docs/data/blueprint_manifest.tsv.
# Every file is checked against the md5 in the BLUEPRINT data index.
# Resumable: files whose md5 already matches are skipped.
#
#   scripts/fetch_blueprint.sh <out_dir> [parallel_jobs]
set -euo pipefail

out=${1:?usage: fetch_blueprint.sh <out_dir> [jobs]}
jobs=${2:-6}
manifest="$(cd "$(dirname "$0")/.." && pwd)/docs/data/blueprint_manifest.tsv"
mkdir -p "$out"

fetch() {
    local url=$1 md5=$2 out=$3
    local f="$out/${url##*/}"
    if [[ -f $f ]] && [[ $(md5sum "$f" | cut -d' ' -f1) == "$md5" ]]; then
        return 0
    fi
    for attempt in 1 2 3; do
        curl -sS --fail --retry 3 --max-time 3600 -o "$f.part" "$url" &&
            [[ $(md5sum "$f.part" | cut -d' ' -f1) == "$md5" ]] &&
            mv "$f.part" "$f" && return 0
        echo "retry $attempt: ${url##*/}" >&2
    done
    echo "FAILED: $url" >&2
    return 1
}
export -f fetch

tail -n +2 "$manifest" | cut -f6,7 |
    xargs -P "$jobs" -L 1 bash -c 'fetch "$0" "$1" "'"$out"'"'

n=$(ls "$out"/*.bw | wc -l)
echo "done: $n bigWig files in $out"
