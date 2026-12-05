# Reproducing the paper's BLUEPRINT figures

The methylTFR preprint's BLUEPRINT analysis (Figure 2, Supplementary Figures 1
and 2) was rerun end to end from public data with methylTFR-rs. The figures
were drawn by the authors' own scripts
([`EpigenomeInformatics/methylTFR_manuscript`](https://github.com/EpigenomeInformatics/methylTFR_manuscript),
`src/blueprint/03`–`09`). The scripts ran twice: once on the authors'
published R deviation matrices and once on the Rust output.

## Data

- **Samples:** 147 healthy BLUEPRINT WGBS methylomes (EBI FTP, GRCh38 CpG
  call and coverage bigWigs), converted to bedMethyl (chr1–22, coverage ≥ 1).
  Manifest: [`data/blueprint_manifest.tsv`](data/blueprint_manifest.tsv).
- **Annotation:** `methylTFRAnnotationHg38` (Zenodo 22206980), JASPAR2020,
  632 motifs, genome-wide and distal.
- **Distal regions:** the paper's distal set was not published. It was rebuilt
  as the union of regions in Supplementary Tables S3 and S4 (74,557 regions):
  [`data/distal_regions_recovered.tsv.gz`](data/distal_regions_recovered.tsv.gz).
  The per-motif site counts implied by the published GC tables confirm it:
  it recovers 93.4–94.3% of the sites of every motif, uniformly. The missing
  sites are on chrX/Y or in regions without covered CpGs.
- **Footprint groups:** five merged cell-type methylomes (mean beta per CpG,
  summed coverage), as in the paper.

## Results

**Same input, R vs Rust.** methylTFR 0.99.9 was run on 4 of the same
converted samples on both motif sets. 75% of values are bit-identical, and the
largest difference is 6.7e-16. Footprint profiles for 5 groups × 5 motifs
match to 1.9e-15, with identical positions and hit counts. R took 22–39 min
per sample; Rust took about 2 min.

**Rust on public data vs the published R matrices.** These differences come
from input preprocessing (RnBeads on the authors' cluster against the public
bigWigs), not from the port.

| Quantity | Genome-wide | Distal |
|---|---|---|
| Deviations, Pearson (147 samples × 632 motifs) | 0.998 | 0.997 |
| PCA sample coordinates, Procrustes (PC1–2) | 0.994 | 0.997 |
| Top-50 differential motifs shared (Fig. 2D) | 49 / 50 | 44 / 50 |
| Z-scores of those 50 motifs, Pearson | 0.991 | 0.997 |
| Variability ranking, Spearman (Supp. Fig. 2A) | — | 0.987 (top 8 identical) |

| Random forest, 20 PCs, 5-fold CV (Fig. 2C) | Committed | Published R, rerun | Rust |
|---|---|---|---|
| methylTFR JASPAR2020 | 0.839 | 0.839 | 0.877 |
| methylTFR JASPAR2020 distal | 0.869 | 0.869 | 0.885 |

Rerunning the authors' script on their own matrices reproduces their
committed accuracies exactly, which validates the figure setup.

![SPI1 observed-minus-expected footprint for the five cell groups, identical from both runs](img/paper/footprint-spi1.png)

## Differences

- **Heatmap row order (Fig. 2D).** Script 06 clusters each run on its own, and
  small changes flip whole dendrogram branches. In a shared row and column
  order (`scripts/paper/aligned_heatmaps.R`) the two heatmaps match. SPI1
  ranks 49th with published R and 71st with Rust.
- **Expected-score variance split (Supp. Fig. 2C).** Between motifs 52% vs
  42%; motif × sample 46% vs 55%. In the Rust run the expected scores span
  about 90% of the published range within each sample, while the observed
  scores and the deviations keep their full spread. Thirteen stimulated
  monocyte samples go the other way. A coverage cutoff of 5 widens the gap, so
  coverage is not the cause. The likely source is the set of CpGs in each
  sample's per-GC-bin means, which RnBeads filtered across the authors' full
  cohort. Both runs still support the panel's conclusion.

## Not reproduced

- Supplementary Figure 2G/H (Altius motif set): no published Altius matrix
  to compare against.
- The 1 kb tiling classifier in Figure 2C: needs more than 31 GB of memory.
  It is a methylation-only baseline, identical for both runs.
- Figures 3–5 and Supplementary Figures 3–5: need RNA, ChIP and single-cell
  data beyond BLUEPRINT.

## Reproduce

```sh
scripts/reproduce_blueprint.sh <work_dir> <annotation> <annotation_distal> <zenodo_rds_dir>
scripts/paper/footprints.sh <work_dir>/groups <annotation_distal> <cache.rds> <footprints.csv>
Rscript scripts/paper/stage_analysis.R <manuscript_repo> <work_dir>/paper/rust/analysis rust <work_dir>/runs
scripts/paper/run_author_script.sh <manuscript_repo> 03_pca_stability_blueprint.R <work_dir>/paper/rust
Rscript scripts/paper/compare.R <work_dir> <out_dir>
```

`run_author_script.sh` rewrites only the cluster paths in each script.
`scripts/paper/shim.R` serves the annotation from the Zenodo files. The
environment variables are documented in both files. The Rust deviations for
147 samples × 2 motif sets took about 7 hours on 16 cores and 31 GB. The four R
reference samples ran alongside them.
