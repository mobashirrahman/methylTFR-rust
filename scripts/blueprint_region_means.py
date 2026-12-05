#!/usr/bin/env python3
"""Region-level methylation matrices for the BLUEPRINT samples: the
non-methylTFR representations in Figure 2B/2C (1 kb tiling and distal regions).

    blueprint_region_means.py <manifest.tsv> <bed_dir> <out_prefix> tiling1kb
    blueprint_region_means.py <manifest.tsv> <bed_dir> <out_prefix> <regions.bed>

Per region and sample: sum(beta * coverage) / sum(coverage) over the CpGs in the
region, which is RnBeads' region.aggregation = "sum" for a sequencing set. A
region with no covered CpG in a sample is NaN; the figure script drops such
regions, as clean_matrix() does with RnBeads' NA.

Tiles follow muRtools::getTilingRegions(width = 1000): [1, 1000], [1001, 2000],
... on chr1-chr22. A regions BED is 0-based half-open; a CpG belongs to the
first region containing its C.

Writes <out_prefix>.bin (float64, regions x samples, column-major, the layout R's
matrix(readBin(...), nrow) expects), <out_prefix>.rows.txt and
<out_prefix>.cols.txt.
"""
import csv
import sys

import numpy as np
import pandas as pd

CHROMS = [f"chr{i}" for i in range(1, 23)]
CHROM_ID = {c: i for i, c in enumerate(CHROMS)}
SHIFT = 32


def regions_tiling():
    # GRCh38 chr1-chr22 lengths, as in the BLUEPRINT bigWig headers.
    lengths = [248956422, 242193529, 198295559, 190214555, 181538259, 170805979,
               159345973, 145138636, 138394717, 133797422, 135086622, 133275309,
               114364328, 107043718, 101991189, 90338345, 83257441, 80373285,
               58617616, 64444167, 46709983, 50818468]
    starts, ends, names = [], [], []
    for cid, (c, n) in enumerate(zip(CHROMS, lengths)):
        s = np.arange(1, n + 1, 1000, dtype=np.int64)
        e = np.minimum(s + 999, n)
        starts.append((cid << SHIFT) | s)
        ends.append((cid << SHIFT) | e)
        names.extend(f"{c}:{a}-{b}" for a, b in zip(s, e))
    return np.concatenate(starts), np.concatenate(ends), names


def regions_bed(path):
    d = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2],
                    names=["c", "s", "e"], comment="#")
    d = d[d["c"].isin(CHROM_ID)]
    cid = d["c"].map(CHROM_ID).to_numpy(np.int64)
    s = (cid << SHIFT) | (d["s"].to_numpy(np.int64) + 1)
    e = (cid << SHIFT) | d["e"].to_numpy(np.int64)
    order = np.argsort(s, kind="stable")
    names = [f"{c}:{a + 1}-{b}" for c, a, b in d[["c", "s", "e"]].itertuples(index=False)]
    return s[order], e[order], [names[i] for i in order]


def main(manifest, bed_dir, out_prefix, spec):
    starts, ends, names = regions_tiling() if spec == "tiling1kb" else regions_bed(spec)
    cols = sorted({r["column"] for r in csv.DictReader(open(manifest), delimiter="\t")})
    out = np.full((len(starts), len(cols)), np.nan)
    for j, col in enumerate(cols):
        d = pd.read_csv(f"{bed_dir}/{col[:-4]}.bed.gz", sep="\t", header=None,
                        usecols=[0, 1, 9, 10], names=["c", "s", "cov", "pct"])
        key = (d["c"].map(CHROM_ID).to_numpy(np.int64) << SHIFT) | d["s"].to_numpy(np.int64)
        cov = d["cov"].to_numpy(np.float64)
        beta = np.round(d["pct"].to_numpy() / 100.0, 6)
        r = np.searchsorted(starts, key, side="right") - 1
        ok = (r >= 0) & (key <= ends[np.maximum(r, 0)])
        num = np.bincount(r[ok], weights=beta[ok] * cov[ok], minlength=len(starts))
        den = np.bincount(r[ok], weights=cov[ok], minlength=len(starts))
        with np.errstate(invalid="ignore", divide="ignore"):
            out[:, j] = np.where(den > 0, num / den, np.nan)
        print(f"{j + 1}/{len(cols)} {col}: {ok.sum()} CpGs in regions",
              file=sys.stderr, flush=True)
    # out.T in C order is out in column-major order.
    np.ascontiguousarray(out.T).tofile(out_prefix + ".bin")
    with open(out_prefix + ".rows.txt", "w") as f:
        f.write("\n".join(names) + "\n")
    with open(out_prefix + ".cols.txt", "w") as f:
        f.write("\n".join(cols) + "\n")
    finite = np.isfinite(out).all(axis=1).sum()
    print(f"{len(names)} regions, {finite} covered in every sample", file=sys.stderr)


if __name__ == "__main__":
    main(*sys.argv[1:5])
