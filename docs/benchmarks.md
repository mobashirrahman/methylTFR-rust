# Benchmarks: how the numbers are produced

This page documents the method behind the performance figures in the README. It
does not restate the figures. Raw per-run results are committed under
`docs/data/`: `bench_small.tsv` for the R-versus-Rust comparison and
`bench_scaling.tsv` for the thread-scaling run. Both have the columns `label`,
`threads`, `run`, `wall_s`, `peak_rss_kb`.

## Inputs

All synthetic inputs come from `examples/gen_synthetic.rs`, a deterministic
generator that needs no data files:

```sh
cargo run --release --example gen_synthetic -- --out DIR [options]
```

It writes `DIR/annotation/` (`gc_windows.tsv`, `motifs.tsv`, one
`gcfreq_NNNN.tsv` per motif and one `tfbs_NNNN.tsv` per motif) and
`DIR/sample0.bismarkCov`. Every scale is an option: `--sites`, `--windows`,
`--motifs`, `--tfbs`, `--chromosomes`, `--span`, `--seed`, `--cells`, `--gzip`.
The defaults are 28,000,000 sites, 7,700,000 GC windows, 500 motifs of 250,000
binding sites each, 25 chromosomes, a 250,000,000 bp span, 101 GC-frequency
columns and the fixed seed `0x5EED123456789ABC`. The generator is a seeded
xorshift64* stream, so the same options produce byte-identical files; the R and
Rust sides therefore run on identical input. GC windows are 30 bp and tiled,
with bins cycling 1 to 5. GC-frequency rows sum to 1 and are rounded with the
same `round6` the pipeline uses. Binding sites are 411 bp wide. The sample is
Bismark coverage format (`chr`, `start`, `end`, `percent`, `methylated`,
`unmethylated`).

The README's small comparison uses 2,000,000 sites and 50 motifs; the scaling
run uses the generator defaults. Both are passed to the generator through the
options above. The real-data comparison in the README uses no synthetic input:
`scripts/export_real_annotation.R` converts the published annotation to the
CLI's TSV directory, and the sample is the ENCODE bedMethyl file recorded in
`docs/data/realdata_manifest.tsv`.

## R against Rust

`scripts/run_benchmarks.sh DATA_DIR OUT_DIR [repeats]` (repeats default 3)
builds `target/release/methyltfr`, then measures each side in turn.

The Rust command is:

```sh
RAYON_NUM_THREADS=8 target/release/methyltfr run \
    --format bismarkcov \
    --annotation DATA_DIR/annotation \
    DATA_DIR/sample0.bismarkCov
```

`RAYON_NUM_THREADS` is the only thread control; the script takes its value from
`METHYTFR_THREADS` and defaults to 8. The R command is:

```sh
Rscript scripts/bench_r.R DATA_DIR OUT_DIR/r.csv
```

`scripts/bench_r.R` loads methylTFR 0.99.9, calls
`read_methylome(sample, "bismarkcov", cov_threshold = 1)`, then
`addGCBintoMethylome(msites, gc_dist, TRUE)`, then `computeDeviation` once per
motif, holding one motif's binding sites at a time. That per-motif loop is
single-threaded. Both commands read `DATA_DIR/annotation` and
`DATA_DIR/sample0.bismarkCov` and write the same CSV shape, so the comparison
measures the same work.

Each run is wrapped in `/usr/bin/time -v -o OUT_DIR/LABEL.N.time`, with stdout
going to a per-run CSV and stderr to `OUT_DIR/LABEL.N.log`. Wall time is the
kernel's elapsed wall clock, converted from `h:mm:ss` or `m:ss.ss` to seconds.
Peak memory is `Maximum resident set size (kbytes)`, the kernel's high-water
mark rather than a sampled value.

After the repeats, `summarise` sorts each run's wall time and peak RSS and takes
the median. Peak RSS is reported in MiB by dividing the KB value by 1024.

The two outputs are diffed. If `rust.run1.csv` and `r.run1.csv` are
byte-identical the script says so; otherwise it runs
`scripts/compare_csv.R`, which compares the values numerically, because R's
`mean()` accumulates in extended precision and its matrix multiplication goes
through BLAS.

`scripts/run_benchmarks.sh` also writes `OUT_DIR/runs.tsv` with one row per run
for every label it measures, in the same five-column layout as the committed
TSVs. Rust rows carry the script's thread count; R rows carry the thread count
that R run uses, which is 1 because the benchmark calls `computeDeviation` one
motif at a time.

## Thread scaling

`scripts/bench_scaling.sh DATA_DIR OUT_TSV [repeats]` (repeats default 3) builds
the release binary and runs the same Rust command as above for thread counts 1,
2, 4, 8 and 16. Each run sets `RAYON_NUM_THREADS` to the thread count under
test, writes stdout to `/dev/null`, and is timed with
`/usr/bin/time -v -o TMPFILE`. Every run appends one row to `OUT_TSV` with the
label `rust`, the thread count, the repeat number, wall time in seconds and peak
RSS in KB. The header line is written first.

## Real data

The R side is `scripts/bench_real_r.R RDS_DIR SAMPLE.bed.gz OUT_CSV [all]`:

```sh
Rscript scripts/bench_real_r.R ANNOTATION_DIR SAMPLE.bed.gz r.csv all
```

It reads the published annotation `.rds` objects directly, calls
`read_methylome(sample, "encode", cov_threshold = 5)`, then
`addGCBintoMethylome`, then `computeDeviation` once per motif, single-threaded.
It writes the same CSV shape and, separately, per-motif timings to
`OUT_CSV.timings.tsv`. The Rust side is the CLI run with `--format encode
--cov-threshold 5`. Both are timed externally with `/usr/bin/time -v`, which is
where the wall time and peak RSS in the README come from.

## Criterion micro-benchmarks

`benches/methyltfr.rs` is a separate, in-process benchmark. It builds all data
in memory before the measured closure, at 400,000 sites, 100,000 GC windows, 4
motifs of 20,000 binding sites and 4 chromosomes, with 30 bp windows and 411 bp
binding sites. It measures interval overlap, GC-bin assignment (both the plain
and swept implementations), one motif end to end (both implementations) and a
whole-run loop. Criterion chooses the iteration count and reports its own
statistics. These numbers describe individual stages; the end-to-end figures in
the README come from `/usr/bin/time` runs above, not from Criterion. Run them
with:

```sh
cargo bench --bench methyltfr
```

## Commands behind the committed numbers

Run on an AMD Ryzen 7 3700X (8 cores, 16 threads) with no other load, three
repeats each, at the commit that added this section.

```sh
G=target/release/examples/gen_synthetic
cargo build --release --example gen_synthetic
$G --out small --sites 2000000 --windows 550000 --motifs 50 --tfbs 250000
$G --out full                      # defaults: 28M sites, 7.7M windows, 500 x 250k

METHYTFR_THREADS=8 scripts/run_benchmarks.sh small out8 3   # R, and Rust on 8 threads
METHYTFR_THREADS=1 scripts/run_benchmarks.sh small out1 3   # Rust on 1 thread
scripts/bench_scaling.sh full docs/data/bench_scaling.tsv 3
```

`docs/data/bench_small.tsv` is `out8/runs.tsv` plus the `rust` rows of
`out1/runs.tsv`. On the small dataset the R and Rust outputs differ by at most
4.4e-16. `scripts/plot_readme_figures.py` draws the README figures from these
two files and from nothing else.
