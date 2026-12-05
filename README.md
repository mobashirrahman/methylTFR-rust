# methylTFR-rs

[![CI](https://github.com/mobashirrahman/methylTFR-rust/actions/workflows/ci.yml/badge.svg)](https://github.com/mobashirrahman/methylTFR-rust/actions/workflows/ci.yml)

A Rust port of the computational core of [methylTFR](https://github.com/EpigenomeInformatics/methylTFR)
(R/Bioconductor), which scores DNA methylation footprints at transcription
factor binding sites.

**In short:** same inputs, same numbers (within 2e-13 of R), **9.5–13× faster**
and **2.4× less memory** on real whole-genome methylomes. Rerun on 147 public
BLUEPRINT methylomes, it reproduces the paper's Figure 2 analysis.

## Results at a glance

| Check | Result |
|---|---|
| Randomized cases vs methylTFR 0.99.9 | 177/177 within 1.3e-13 (84 exact); 23/23 R errors reproduced |
| Bundled BATF example | differs from R by 2.2e-16 |
| Six methylome parsers | bit-identical to `read_methylome()` |
| R `round` / `seq` / `cut` | bit-identical |
| 4 real ENCODE methylomes × 632 motifs | all agree, worst 1.79e-13 |
| Footprint profiles vs methylTFR 0.99.9 | 179/179 within 4.1e-15; 23/23 R errors reproduced |
| 1 → 16 threads | byte-identical output |
| Published values (paper, Fig. 2E) | SPI1 −0.093 vs −0.09; CEBPB −0.025 vs 0.01 ("unchanged") |
| Paper's BLUEPRINT figures, 147 samples | deviations r = 0.998 vs published R; same cell-type structure |

Tolerance in every test is 1e-10. R sums in extended precision and uses BLAS,
so the last digit or two can differ. Known divergences:
[`docs/divergences.md`](docs/divergences.md).

## Parity

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/parity-dark.svg">
  <img src="docs/img/parity-light.svg" alt="Of 177 randomized cases, 84 match R exactly and the rest differ by at most about 1e-13, against a test tolerance of 1e-10." width="680">
</picture>

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/realparity-dark.svg">
  <img src="docs/img/realparity-light.svg" alt="Across 632 motifs on a real T-cell methylome: 3 match R exactly, 6 differ by about 1e-16, 88 by about 1e-15, 528 by about 1e-14 and 7 by about 1e-13, against a test tolerance of 1e-10." width="680">
</picture>

## Real data

The four ENCODE WGBS methylomes the methylTFR paper validates on (GRCh38
bedMethyl, coverage ≥ 5), against the published `methylTFRAnnotationHg38`
annotation: 632 JASPAR2020 motifs, 263M binding sites, 103M GC windows.
Rust ran on 16 threads.

| Sample | Rust | R | Speedup | Rust peak | R peak | Max abs diff |
|---|---|---|---|---|---|---|
| T cell (`ENCFF355UVU`)¹ | 243 s | 2310 s | 9.5× | 6.4 GiB | 15.3 GiB | 1.43e-13 |
| GM12878 (`ENCFF279HCL`) | 199 s | 2619 s | 13.2× | 6.8 GiB | 15.7 GiB | 1.46e-13 |
| CD14+ monocyte (`ENCFF451WIY`) | 175 s | 2233 s | 12.8× | 6.5 GiB | 15.5 GiB | 1.17e-13 |
| B cell (`ENCFF774VLD`) | 172 s | 2202 s | 12.8× | 6.4 GiB | 15.4 GiB | 1.79e-13 |

¹ Single run, on a different machine state. The other three are the mean of 3
Rust runs against 1 R run, on an idle machine.

The pipeline also reproduces published values. The methylation depletion at
motif centres in T cells matches Figure 2E of the paper:

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/footprint-dark.svg">
  <img src="docs/img/footprint-light.svg" alt="Methylation depletion at motif centres on a real T cell: SPI1 -0.093 against the paper's -0.09, CEBPB -0.025 against the paper's 0.01, and FOSL1::JUND -0.070, reported as depleted." width="680">
</picture>

Accessions and SHA-256 sums: [`docs/data/realdata_manifest.tsv`](docs/data/realdata_manifest.tsv),
[`realdata_manifest_extra.tsv`](docs/data/realdata_manifest_extra.tsv). Raw
timings: [`docs/data/`](docs/data/). Reproduce with
`scripts/reproduce_benchmarks.sh`.

## Reproducing the paper

The BLUEPRINT analysis of the methylTFR preprint (Figure 2, Supplementary
Figures 1–2) was rerun from the 147 public healthy WGBS methylomes. Rust
computed the deviations and footprints. The authors' own figure scripts drew
the plots, run unchanged except for paths. The left-hand panels below use the
authors' published R matrices and the right-hand panels use the Rust output.

| Check | Result |
|---|---|
| Same input, R vs Rust (4 samples × 2 motif sets × 632 motifs) | max diff 6.7e-16; footprints 1.9e-15 |
| Rust on public data vs published R matrices | Pearson 0.998 genome-wide, 0.997 distal |
| PCA sample coordinates (Fig. 2B) | Procrustes 0.997 |
| Top-50 differential motifs (Fig. 2D) | 49/50 genome-wide, 44/50 distal |
| Cell-type random forest (Fig. 2C) | 0.885 vs 0.869 (distal), 0.877 vs 0.839 |
| Motif variability ranking (Supp. Fig. 2A) | Spearman 0.987, top 8 identical |

![PCA of distal deviations: the published R matrix and methylTFR-rs separate myeloid, lymphoid and plasma cells the same way](docs/img/paper/pca-distal.png)

![Top 50 differential motifs, drawn in the same row and sample order for both runs](docs/img/paper/heatmap-genome.png)

The paper's distal region set was not published. It was rebuilt from the
supplementary tables and checked against the per-motif site counts implied by
the published GC tables. The residual differences come from preprocessing:
the authors used RnBeads on their cluster, and this run used the public
bigWigs. On identical inputs, R and Rust agree to 1e-15. Details, the
differences and the full pipeline: [`docs/paper-figures.md`](docs/paper-figures.md).

## Synthetic benchmarks

AMD Ryzen 7 3700X (8 cores/16 threads), median of 3 runs, `/usr/bin/time`.

**Against R:** 2M sites, 550k GC windows, 50 motifs × 250k binding sites.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/benchmark-dark.svg">
  <img src="docs/img/benchmark-light.svg" alt="Wall time: 44.1 s in R, 6.60 s in Rust on one thread, 3.41 s on eight threads. Peak memory: 980 MiB in R, 390 MiB in Rust on one thread, 500 MiB on eight." width="680">
</picture>

**Thread scaling:** 28M sites, 7.7M GC windows, 500 motifs × 250k binding sites.
Peak memory stays at 2.5–2.6 GiB.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/scaling-dark.svg">
  <img src="docs/img/scaling-light.svg" alt="Wall time by threads: 481 s on 1, 249 s on 2, 136 s on 4, 82 s on 8, 65 s on 16." width="680">
</picture>

Method: [`docs/benchmarks.md`](docs/benchmarks.md).

## Install and use

```sh
cargo install --git https://github.com/mobashirrahman/methylTFR-rust   # Rust ≥ 1.85
```

```sh
methyltfr run --format bismarkcov --annotation tests/fixtures/batf sample_1.cov
```

```
sample,motif,deviation,expected_deviation
sample_1.cov,BATF,1.7474268004931508,0.9798459267795762
```

- **Footprints:** `methyltfr footprint --motif SPI1 ...` writes the observed
  and GC-expected methylation profile around the binding sites, per position,
  as in `plotExpectedFootprint()`.
- **Formats:** `epp`, `bissnp`, `allc`, `bismarkcytosine`, `bismarkcov`, `encode`.
- **Flags:** `--motif`, `--enhancer`, `--strand-aware`, `--cov-threshold`,
  `--keep-going`, `-o`. Set the thread count with `RAYON_NUM_THREADS`
  (default: all cores).
- **Annotation directory:** holds `gc_windows.tsv` and a `motifs.tsv` manifest
  that points to one TFBS file and one GC-frequency matrix per motif.
  `scripts/export_reference_data.R` and `scripts/export_real_annotation.R`
  convert methylTFR's R objects into this layout.

## What it computes

For each sample and motif: is methylation at the binding-site centre lower or
higher than in the flanks, beyond what GC content predicts? Sites within ±250 bp
of each TFBS centre are averaged in five intervals, and
`D = middle / mean(first, last)`. The output is `deviation = D_observed − D_expected`,
where `D_expected` comes from the motif's GC frequencies and the sample's
per-GC-bin mean methylation.

**Scope.** Ported: parsing, GC-bin means, expected profiles, TFBS matching,
deviation, footprint profiles, enhancer restriction, strand-aware mode, CLI. Not ported: plotting,
the `methylTFRdeviations` object and z-scores, differential testing, variability
ranking, RnBeads input, AnnotationHub.

## Development

```sh
cargo fmt --check && cargo clippy --all-targets -- -D warnings && cargo test --release
```

All test expectations are generated by R at the pinned upstream commit
[`8aeab03`](https://github.com/EpigenomeInformatics/methylTFR/commit/8aeab03cb469a9c213b7cd7fd2cbe6eeb8db5856)
and committed; none are written by hand. The port was built with AI models
following [`docs/AGENT_PLAN.md`](docs/AGENT_PLAN.md), under one rule: no
tolerance, fixture or expected value could be changed to make a test pass.

## Credits and licence

methylTFR is by Irem B. Gündüz, Sarath Kumar Murugan and Fabian Mueller
(Epigenome Informatics), MIT licensed. This port contains none of its code;
test fixtures derive from its example data ([`NOTICE`](NOTICE)). Real-data
inputs: ENCODE, and `methylTFRAnnotationHg38` (Zenodo 22206980, CC-BY 4.0).
Neither is redistributed. Paper: Gündüz, Nitsch, Murugan and Mueller,
*methylTFR: Computational quantification of transcription factor activity from
DNA methylation*, bioRxiv [doi:10.64898/2026.09.29.755279](https://doi.org/10.64898/2026.09.29.755279).

Released under the [MIT licence](LICENSE). Citation: [`CITATION.cff`](CITATION.cff).
