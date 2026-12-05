# Changelog

All notable changes to this project are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-05

### Added

- Repository skeleton and a pinned upstream reference: methylTFR 0.99.9 at
  commit `8aeab03cb469a9c213b7cd7fd2cbe6eeb8db5856`, with the known
  divergences documented in `docs/divergences.md`.
- A Tier A R environment, reference oracles and outputs, and portable fixtures
  exported from upstream `inst/extdata`.
- R numeric oracles for `round`, `seq` and `cut`, reproduced bit-identically in
  the Rust `rmath` module.
- The model, portable IO, interval index and numeric primitives, with their
  test suite.
- The six methylome parsers (`epp`, `bissnp`, `allc`, `bismarkcytosine`, `bismarkcov`,
  `encode`) and the `methyltfr` CLI.
- A differential suite of randomized cases scored by methylTFR 0.99.9.
- Sweep-based interval overlap, motif-level parallelism, and the benchmark
  harness.
- A README with parity results, benchmark figures and the build workflow.
- Validation on a real whole-genome ENCODE methylome against the published
  hg38 JASPAR2020 annotation.
- Streaming of binding sites in bounded batches, so peak memory no longer grows
  with the annotation.
- `methyltfr footprint`: per-position observed and GC-expected methylation
  profiles around binding sites (upstream `computeFootprint` and
  `computeExpectedFootprint`). Checked against R on 179 cases, worst 4.1e-15.
- A reproduction of the paper's BLUEPRINT analysis (Figure 2, Supplementary
  Figures 1–2) on 147 public methylomes, with the authors' figure scripts
  driven by both implementations (`scripts/reproduce_blueprint.sh`,
  `scripts/paper/`, `docs/paper-figures.md`).

### Fixed

- The crate's `include` list now anchors every pattern at the crate root, so
  `cargo package` no longer picks up the upstream checkout's `README.md`,
  `LICENSE` and `CITATION.cff` from `reference/`.

### Scope

Ported: methylome parsing, GC-bin means, expected profiles, TFBS matching,
deviation, footprint profiles, enhancer restriction, strand-aware mode, CLI.

Not ported: plotting, the `methylTFRdeviations` object and its z-scores,
differential testing, variability ranking, RnBeads input, AnnotationHub. The
annotation packages are not redistributed here.

### Parity

Checked against methylTFR 0.99.9. Of 177 randomized cases scored by R, 84 match
in every digit of every value and the worst differs by 1.3e-13, against a test
tolerance of 1e-10. The bundled BATF example differs from R by 2.2e-16, all 23
further cases where R raises an error also fail in Rust, the six parsers are
bit-identical to `read_methylome()`, the R numeric primitives are bit-identical
on R-generated tables, and output files are byte-identical from 1 to 16
threads. On the real whole-genome data, all 632 motifs agree within 1.428e-13
against the same tolerance.

The output is not byte-identical to R's: R sums in extended precision and
multiplies matrices through BLAS, so the last digit or two can differ.
