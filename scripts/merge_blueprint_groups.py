#!/usr/bin/env python3
"""Merge BLUEPRINT samples into the five cell-type groups the paper's footprint
panels use (Figure 2E, Supplementary Figure 2E/F), as RnBeads::mergeSamples
does for a sequencing set: per CpG, the mean beta over the samples that cover
it, and the summed coverage.

    merge_blueprint_groups.py <manifest.tsv> <bed_dir> <out_dir> [group...]

Groups follow map_cellType5Group in the authors' 04_mFoots_allcelltypes.R.
Each output is bedMethyl with the same column layout as the per-sample files
(scripts/blueprint_to_bedmethyl.py), so both tools read it as `--format
encode`.
"""
import csv
import gzip
import os
import sys

import numpy as np
import pandas as pd

GROUPS = {
    "Bcell_mem": {"Bcell_mem", "Bcell_gc"},
    "Bcell_naive": {"Bcell_naive", "Bcell_pre"},
    "Tcell": {"TCD4", "TCD4_cenM", "TCD4_effM", "TCD8", "TCD8_cenM",
              "TCD8_effM", "TCD8_term", "Treg"},
    "Monocytes": {"Mono"},
    "Granulocytes": {"Neut_band", "Neut_mat", "Neut_meta", "Neut_myel",
                     "Neut_segm", "Eosi_mat"},
}
CHROMS = [f"chr{i}" for i in range(1, 23)]
CHROM_ID = {c: i for i, c in enumerate(CHROMS)}


def read_sample(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 9, 10],
                    names=["chr", "start", "cov", "pct"],
                    dtype={"chr": str, "start": np.int64, "cov": np.int64,
                           "pct": np.float64})
    key = d["chr"].map(CHROM_ID).to_numpy(np.int64) << 32 | d["start"].to_numpy()
    # The same rounding the parser applies, so the merge averages the betas
    # methylTFR itself would see for each sample.
    beta = np.round(d["pct"].to_numpy() / 100.0, 6)
    return key, beta, d["cov"].to_numpy(np.int64)


def merge(paths):
    keys = np.empty(0, np.int64)
    sums = np.empty(0)
    n = np.empty(0, np.int64)
    cov = np.empty(0, np.int64)
    for p in paths:
        k, b, c = read_sample(p)
        union = np.union1d(keys, k)
        s2 = np.zeros(len(union))
        n2 = np.zeros(len(union), np.int64)
        c2 = np.zeros(len(union), np.int64)
        old = np.searchsorted(union, keys)
        s2[old] += sums
        n2[old] += n
        c2[old] += cov
        new = np.searchsorted(union, k)
        s2[new] += b
        n2[new] += 1
        c2[new] += c
        keys, sums, n, cov = union, s2, n2, c2
        print(f"  {os.path.basename(p)}: {len(k)} sites, union {len(keys)}",
              file=sys.stderr, flush=True)
    return keys, sums / n, cov


def main(manifest, bed_dir, out_dir, wanted):
    rows = [r for r in csv.DictReader(open(manifest), delimiter="\t")
            if r["kind"] == "call"]
    os.makedirs(out_dir, exist_ok=True)
    for group in wanted:
        members = sorted(r["column"] for r in rows if r["cell_type"] in GROUPS[group])
        paths = [os.path.join(bed_dir, m[:-4] + ".bed.gz") for m in members]
        print(f"{group}: {len(paths)} samples", file=sys.stderr, flush=True)
        keys, beta, cov = merge(paths)
        chrom = np.array(CHROMS)[keys >> 32]
        start = keys & 0xFFFFFFFF
        out = os.path.join(out_dir, f"{group}.bed.gz")
        with gzip.open(out + ".part", "wt", compresslevel=1) as f:
            pd.DataFrame({
                "chr": chrom, "s": start, "e": start + 1, "name": ".",
                "score": 0, "strand": "*", "ts": start, "te": start + 1,
                "rgb": 0, "cov": cov,
                # Six decimals of beta survive the parser's round(pct/100, 6).
                "pct": np.char.mod("%.4f", beta * 100.0),
            }).to_csv(f, sep="\t", header=False, index=False)
        os.replace(out + ".part", out)
        with open(os.path.join(out_dir, f"{group}.members.txt"), "w") as f:
            f.write("\n".join(members) + "\n")
        print(f"{group}: wrote {len(keys)} sites to {out}", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:] or list(GROUPS))
