# methylTFR-rs

[![CI](https://github.com/mobashirrahman/methylTFR-rust/actions/workflows/ci.yml/badge.svg)](https://github.com/mobashirrahman/methylTFR-rust/actions/workflows/ci.yml)

A Rust port of the computational core of [methylTFR](https://github.com/EpigenomeInformatics/methylTFR),
the R/Bioconductor package that scores DNA methylation footprints at
transcription factor binding sites.

It reads the same six methylation call formats, does the same arithmetic, and
agrees with the R package to about 13 decimal places. On real whole-genome
methylomes it is 9.5–13× faster than R and uses 2.3–2.4× less memory; on a 2M-site
benchmark it is 6.7× faster on one thread and 12.9× on eight.

> Status: the core calculation is ported and verified against methylTFR 0.99.9.
> It has been tested on the package's bundled example, on synthetic data, and on
> a real whole-genome T-cell methylome — one of the four ENCODE samples the
> methylTFR paper itself validates on — against the published hg38 JASPAR2020
> annotation. See [Real data](#real-data). Plotting, statistics and the
> Bioconductor object layer are out of scope; see [Scope](#scope).

## What it computes

For each sample and motif, methylTFR asks: is methylation at the centre of this
factor's binding sites lower or higher than in the flanks, beyond what GC
content alone would predict?

```mermaid
flowchart TD
    A[Methylation calls<br/>epp, bissnp, allc, bismark, encode] --> B[Parse and filter by coverage]
    B --> C[Overlap sites with<br/>genome-wide GC windows]
    C --> D[Mean methylation<br/>per GC bin 1 to 5]
    B --> E[Find sites inside each TFBS,<br/>widened by 130 bp]
    E --> F[Observed profile:<br/>methylation by distance to TFBS centre]
    D --> G[Expected profile:<br/>motif GC frequencies × bin means]
    F --> H[Observed D]
    G --> I[Expected D]
    H --> J[deviation = observed D − expected D]
    I --> J
```

`D` compares the middle of a profile with its edges. Positions are cut into five
intervals between −250 and +250 bp, each interval is averaged, and
`D = middle / mean(first, last)`. A value below 1 means the binding site is less
methylated than its surroundings. Subtracting the expected `D` removes the part
of that signal explained by GC content.

## Install

From git:

```sh
cargo install --git https://github.com/mobashirrahman/methylTFR-rust
```

Or build from source:

```sh
cargo build --release
```

The minimum supported Rust version is 1.85.

## Usage

```sh
cargo build --release

target/release/methyltfr run \
    --format bismarkcov \
    --annotation tests/fixtures/batf \
    sample_1.cov
```

```
sample,motif,deviation,expected_deviation
sample_1.cov,BATF,1.7474268004931508,0.9798459267795762
```

The annotation directory holds `gc_windows.tsv` and a `motifs.tsv` manifest
pointing at one TFBS file and one GC-frequency matrix per motif.
`scripts/export_reference_data.R` converts methylTFR's `.rda` objects into these
plain TSV files. Other flags: `--motif`, `--enhancer`, `--strand-aware`,
`--cov-threshold`, `--keep-going`, `-o`.

## Parity with the R package

Parity came first; nothing was optimised until it held. Everything is checked
against methylTFR 0.99.9 at commit
[`8aeab03`](https://github.com/EpigenomeInformatics/methylTFR/commit/8aeab03cb469a9c213b7cd7fd2cbe6eeb8db5856).

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/parity-dark.svg">
  <img src="docs/img/parity-light.svg" alt="Of 177 randomized cases, 84 match R exactly and the rest differ by at most about 1e-13, against a test tolerance of 1e-10." width="680">
</picture>

Of 177 randomized cases scored by R, 84 match in every digit of every value and
the worst differs by 1.3e-13. The other checks:

- **Bundled BATF example:** differs from R by 2.2e-16, the last bit.
- **Error behaviour:** all 23 further cases where R raises an error also fail in Rust.
- **Parsers, six formats:** scores and coverage bit-identical to `read_methylome()`.
- **R numeric primitives** (`round`, `seq`, `cut`): bit-identical on R-generated tables.
- **1 to 16 threads:** output files byte-identical.

The output is not byte-identical to R's, and is not meant to be: R sums in
extended precision and multiplies matrices through BLAS, so the last digit or
two can differ. Across thread counts the Rust output *is* byte-identical,
because parallelism is over motifs and never reorders a sum.

Getting this close meant reproducing R behaviour that is easy to get wrong:

- `round(x, 6)` is not `(x * 1e6).round() / 1e6`. R gives `1/128 → 0.007812`;
  the naive version gives `0.007813`.
- `round()` goes half-to-even, which decides TFBS midpoints whenever the window
  width is even.
- The expected profile has no position 0 when its length is even.
- A methylation site spanning two GC windows is counted in both.

The three places where the port knowingly differs are listed in
[`docs/divergences.md`](docs/divergences.md).

## Real data

Everything above is synthetic or bundled example data. This section is the same
comparison on a real published dataset, chosen because the methylTFR paper uses
it itself.

**The sample.** `ENCFF355UVU`, from ENCODE experiment `ENCSR663MXB`: a primary
human T cell, whole-genome bisulfite sequencing, GRCh38 bedMethyl, 58,607,924
CpG records. The paper's data availability section names four ENCODE methylomes
for its validation analysis — GM12878 (`ENCSR890UQO`), CD14+ monocytes
(`ENCSR017BUL`), B cells (`ENCSR284TCU`) and T cells (`ENCSR663MXB`) — and this
is the T-cell one, in the exact format and with the exact filter its methods
specify: *"ENCODE (GRCh38 bedMethyl, CpGs with coverage of at least 5)"*. That
filter leaves 40,410,035 sites.

**The annotation.** The published `methylTFRAnnotationHg38` objects (Zenodo record
22206980, CC-BY 4.0), the same ones the authors use: 632 JASPAR2020 motifs,
263,425,993 binding sites, 102,942,317 GC windows. `scripts/export_real_annotation.R`
converts them to the CLI's TSV directory, and
`scripts/verify_real_annotation.R` then checks the conversion back against the
originals — 1,904 checks, every GC-frequency value compared at 17 significant
digits, every GC-window column over all 102.9M rows. Both implementations
therefore solve the same problem, not two nearly identical ones.

**Agreement.** All 632 motifs, worst case 1.428e-13 against a tolerance of
1e-10. Only 3 motifs match R in every digit, which is expected and not a
regression: a single motif here averages millions of methylation calls, so the
extended-precision difference R introduces has far more places to accumulate
than it did on the small randomized cases. The magnitude is the same 1e-13.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/realparity-dark.svg">
  <img src="docs/img/realparity-light.svg" alt="Across 632 motifs on real data: 3 match R exactly, 6 differ by about 1e-16, 88 by about 1e-15, 528 by about 1e-14 and 7 by about 1e-13, against a test tolerance of 1e-10." width="680">
</picture>

**Speed and memory**, single run each, `/usr/bin/time`, Rust on all 16 threads.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/realbench-dark.svg">
  <img src="docs/img/realbench-light.svg" alt="Wall time: 2310 s in R against 243 s in Rust on 16 threads, 9.5 times faster. Peak memory: 15.3 GiB in R against 6.4 GiB in Rust." width="680">
</picture>

**Three more samples.** The paper's other three ENCODE methylomes, same procedure
(coverage ≥ 5, 632 motifs, 16 threads), run on an otherwise idle machine: Rust
three runs per sample, R one. Accessions, checksums and filtered site counts are in
[`docs/data/realdata_manifest_extra.tsv`](docs/data/realdata_manifest_extra.tsv).

| Sample | Rust wall (mean of 3) | R wall | Speedup | Rust peak | R peak | Max abs diff |
|---|---|---|---|---|---|---|
| GM12878 (`ENCFF279HCL`) | 198.6 s | 2619 s | 13.2× | 6.8 GiB | 15.7 GiB | 1.46e-13 |
| CD14+ monocyte (`ENCFF451WIY`) | 174.7 s | 2233 s | 12.8× | 6.5 GiB | 15.5 GiB | 1.17e-13 |
| B cell (`ENCFF774VLD`) | 172.2 s | 2202 s | 12.8× | 6.4 GiB | 15.4 GiB | 1.79e-13 |

All 632 motifs agree on every sample. Rust's three runs per sample agree within
about 1 s. The T-cell run above was timed on a different machine state, so its
243 s is not directly comparable with these. Raw timings:
[`realdata_bench_all.tsv`](docs/data/realdata_bench_all.tsv) and
[`realdata_bench_all_parity.tsv`](docs/data/realdata_bench_all_parity.tsv);
`scripts/reproduce_benchmarks.sh` regenerates them.

Binding sites are streamed one batch at a time and the GC windows are freed once
the bin means exist, so peak memory no longer grows with the annotation. That
halved the peak, from 12.3 to 6.4 GiB, for 12% more wall time (216.8 s to
243.0 s) and byte-identical output. Each sample's sites stay resident: 1.6 GB
here.

**The result**, which is the point of running on real data at all: 632
transcription factor activity scores from an actual T cell.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/realresult-dark.svg">
  <img src="docs/img/realresult-light.svg" alt="Deviation scores for 632 motifs on a real T-cell methylome range from -0.14 to +0.38, mean -0.01." width="680">
</picture>

### The paper's own numbers come out

The strongest available check is whether this setup reproduces a result the
authors published. Their Figure 2E reports one number per motif per cell type
from the aggregate methylation profile around motif occurrences; for T cells it
gives CEBPB `0.01` ("unchanged") and SPI1 `-0.09` (mildly depleted), and notes
that FOSL1::JUND is depleted in all four populations.

`scripts/footprint_check.R` asks the reference build that question directly.
Their summary statistic is in their analysis code rather than in the package, so
the script uses a plainly defined one on the same scale — mean methylation in
the middle interval against the mean of the two outer intervals, minus one, over
the same five position intervals methylTFR's own arithmetic uses — and says so
in its output. It is whole-genome, not restricted to the distal regions the paper
uses, and it is one ENCODE sample rather than the paper's BLUEPRINT population.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/footprint-dark.svg">
  <img src="docs/img/footprint-light.svg" alt="Methylation depletion at motif centres on a real T cell: SPI1 -0.093 against the paper's -0.09, CEBPB -0.025 against the paper's 0.01, and FOSL1::JUND -0.070, which the paper reports as depleted without a single value." width="680">
</picture>

SPI1 lands on the published value. CEBPB comes out slightly negative but small
enough to still read as "unchanged", which is what the paper says it is.
FOSL1::JUND is depleted, as reported, though the paper gives no single number for
it. Two independent published values coming out of a pipeline that was never
tuned on them is good evidence that the sample, the annotation and the arithmetic
are all right.

Reproducing the run needs no data in this repository. The sample and the
annotation are downloaded from ENCODE and Zenodo, and
[`docs/data/realdata_manifest.tsv`](docs/data/realdata_manifest.tsv) records every
accession and SHA-256:

```sh
Rscript scripts/export_real_annotation.R <annotation_dir> <out_dir> all
Rscript scripts/verify_real_annotation.R <annotation_dir> <out_dir>
Rscript scripts/bench_real_r.R <annotation_dir> <sample.bed.gz> r.csv all
target/release/methyltfr run --format encode --annotation <out_dir> \
    --cov-threshold 5 -o rust.csv <sample.bed.gz>
python3 scripts/realdata_report.py <run_dir>
python3 scripts/plot_readme_figures.py
```

## Performance

Measured on an AMD Ryzen 7 3700X (8 cores, 16 threads); median of three runs,
wall time and peak RSS from `/usr/bin/time`. Inputs are synthetic. The method
behind these numbers is described in [`docs/benchmarks.md`](docs/benchmarks.md),
and the raw per-run results are under [`docs/data/`](docs/data/).

**Against R** — 2M sites, 550k GC windows, 50 motifs × 250k binding sites. R is methylTFR 0.99.9 calling
`computeDeviation` once per motif on a single thread.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/benchmark-dark.svg">
  <img src="docs/img/benchmark-light.svg" alt="Wall time: 44.1 s in R, 6.60 s in Rust on one thread, 3.41 s on eight threads. Peak memory: 980 MiB in R, 390 MiB in Rust on one thread, 500 MiB on eight." width="680">
</picture>

**Thread scaling** — 28M sites, 7.7M GC windows, 500 motifs × 250k binding sites.

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="docs/img/scaling-dark.svg">
  <img src="docs/img/scaling-light.svg" alt="Wall time by threads: 481 s on 1, 249 s on 2, 136 s on 4, 82 s on 8, 65 s on 16." width="680">
</picture>

Peak memory is 2.5 GiB up to 8 threads and 2.6 GiB on 16. Scaling flattens past 8 threads,
the machine's physical core count. Not yet measured: R on the 28M-site
dataset, and R with multiple workers.

[Real data](#real-data) repeats the comparison on a published whole-genome
methylome, where R takes 37–44 minutes and Rust takes 2.9–4.1 minutes for the same
632 motifs across four samples.

## How it was built

This port was written with AI models, with me directing and checking the work.
The workflow was the interesting part:

1. **Read the source, not the docs.** A large model read the R implementation
   and re-ran the bundled example in plain R before any Rust existed. That
   surfaced the rounding rules above, and showed that the "expected" numbers in
   the published vignette were stale: the example data had changed after the
   vignette was rendered.
2. **Write a spec a small model can follow.** The findings became
   [`docs/AGENT_PLAN.md`](docs/AGENT_PLAN.md): every rule stated in Rust terms,
   split into small tasks, each with one command that proves it is done.
3. **Let R be the judge.** Test expectations are never typed by hand. R
   generates them, they are committed, and CI runs Rust alone against them.
4. **Hand implementation to a smaller model.** It worked through the tasks:
   numeric primitives first, then intervals, the core, parsers, CLI, and the
   200-case differential suite.
5. **Verify independently.** The large model re-ran the full test suite and
   re-did the benchmarks on a quiet machine, discarding an earlier set taken
   while another job was loading the CPU.

The rule that made it work: the models were not allowed to change a tolerance,
a fixture or an expected value to make a test pass.

## Scope

Ported: methylome parsing, GC-bin means, expected profiles, TFBS matching,
deviation, enhancer restriction, strand-aware mode, CLI.

Not ported: plotting, the `methylTFRdeviations` object and its z-scores,
differential testing, variability ranking, RnBeads input, AnnotationHub. The
annotation packages are not redistributed here.

## Development

```sh
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test --release        # 189 tests
```

## Credits and licence

methylTFR is by Irem B. Gündüz, Sarath Kumar Murugan and Fabian Mueller
(Epigenome Informatics), MIT licensed. This port contains none of its source
code; the test fixtures are derived from its example data. See [`NOTICE`](NOTICE).

The [Real data](#real-data) section uses `ENCSR663MXB` from ENCODE and the
`methylTFRAnnotationHg38` annotation from Zenodo record 22206980 (CC-BY 4.0).
Neither is redistributed here. The sample and the results drawn from the
methylTFR paper are cited as: Gündüz, Nitsch, Murugan and Mueller, *methylTFR:
Computational quantification of transcription factor activity from DNA
methylation*, bioRxiv [doi:10.64898/2026.09.29.755279](https://doi.org/10.64898/2026.09.29.755279).

methylTFR-rs is released under the [MIT licence](LICENSE). Citation metadata is
in [`CITATION.cff`](CITATION.cff).
