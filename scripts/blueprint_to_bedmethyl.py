#!/usr/bin/env python3
"""Convert one BLUEPRINT WGBS sample (CpG methylation + coverage bigWigs) to
the ENCODE bedMethyl layout both methylTFR and `methyltfr --format encode` read.

    blueprint_to_bedmethyl.py <call.bw> <cov.bw> > sample.bed

BLUEPRINT stores one strand-merged CpG per 2 bp interval, 0-based half-open
[s, s+2). Columns 2 and 3 are written as s+1 and s+2: methylTFR's encode
parser copies them verbatim into a 1-based closed range, so every CpG becomes
[C, C+1], the same width-2 site RnBeads hands methylTFR for a strand-merged
sequencing set.

Only chr1-chr22 are written, matching the authors' RnBeads preprocessing
(`filtering.sex.chromosomes.removal = TRUE`). Column 11 is the methylation
percentage with 4 decimals, so the parser's round(pct / 100, 6) keeps the full
six-digit beta value. Sites without coverage are not in the bigWig at all.
"""
import sys

import pyBigWig

AUTOSOMES = [f"chr{i}" for i in range(1, 23)]


def main(call_path: str, cov_path: str) -> None:
    call = pyBigWig.open(call_path)
    cov = pyBigWig.open(cov_path)
    out = sys.stdout
    n = 0
    for chrom in AUTOSOMES:
        if chrom not in call.chroms():
            continue
        beta = call.intervals(chrom) or ()
        depth = {s: v for s, _, v in (cov.intervals(chrom) or ())}
        lines = []
        for s, e, b in beta:
            c = depth.get(s)
            if c is None or c < 1 or b != b:
                continue
            c = int(round(c))
            lines.append(
                f"{chrom}\t{s + 1}\t{e}\t.\t0\t*\t{s + 1}\t{e}\t0\t{c}\t{b * 100:.4f}\n"
            )
        out.writelines(lines)
        n += len(lines)
    print(f"{call_path}: {n} CpGs", file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
