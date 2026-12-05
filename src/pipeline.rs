//! The run (`docs/AGENT_PLAN.md` section 2.8 run-level rules, T23).
//!
//! One pass per sample, then one pass per motif, sequentially, in manifest order.
//! Upstream splits the motifs into chunks and hands each chunk to
//! `BiocParallel`; with `threads = 1` that is a `SerialParam`, so the sequential
//! order here *is* the order upstream produces by default.
//!
//! Two rules that are easy to miss:
//!
//! * When an enhancer is supplied it reduces the **GC windows** once, before any
//!   bin mean is computed, *and* filters the resized TFBS. Both happen, so the
//!   bin means themselves change with the enhancer.
//! * Upstream aborts the whole run on a sample with no GC hits, a motif with no
//!   hits inside its binding sites, or a bin-count mismatch. The default here
//!   does the same. `--keep-going` is a Rust extension, off by default, that
//!   writes `NA` for that cell and logs why; see `docs/divergences.md` D3.

use std::path::{Path, PathBuf};
use std::sync::Arc;

use rayon::prelude::*;

use crate::deviation::{
    Deviation, compute_observed, compute_observed_swept, deviations, motif_width_of,
};
use crate::error::{Error, Result};
use crate::expected::{Profile, compute_expectations};
use crate::gc::{GcBins, bin_means_swept, reduce_windows_by_enhancer};
use crate::intervals::StartIndex;
use crate::io::methylome::read_methylome;
use crate::io::portable::{read_annotation, read_msites};
use crate::model::{
    Annotation, ChromTable, GcFreq, Methylome, MotifAnnotation, Range, Site, SortedMethylome, Tfbs,
};

/// How one sample file should be read.
#[derive(Clone, Debug)]
pub enum InputFormat {
    /// `msites.tsv`, the portable form used by the fixtures and the
    /// differential cases.
    Portable,
    /// One of the six methylation formats `read_methylome()` accepts.
    Methylome(String),
}

/// Run-level knobs.
#[derive(Clone, Debug)]
pub struct Options {
    /// `ignoreStrand`, default `true` upstream and here.
    pub ignore_strand: bool,
    /// `cov_threshold`, default 1.
    pub cov_threshold: f64,
    /// Rust extension: write `NA` and keep going instead of aborting.
    pub keep_going: bool,
    pub enhancer: Option<PathBuf>,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            ignore_strand: true,
            cov_threshold: 1.0,
            keep_going: false,
            enhancer: None,
        }
    }
}

/// One output row. `None` in a numeric column is written as `NA`.
#[derive(Clone, Debug, PartialEq)]
pub struct Row {
    pub sample: String,
    pub motif: String,
    pub deviation: Option<f64>,
    pub expected_deviation: Option<f64>,
}

/// One sample to process. Its identifier is the file's basename, which is what
/// upstream uses (`sample_ids = basename(files_list)`).
#[derive(Clone, Debug)]
pub struct Sample {
    pub path: PathBuf,
    pub format: InputFormat,
}

impl Sample {
    pub fn id(&self) -> String {
        sample_id(&self.path)
    }
}

/// `basename()` as R defines it: the last path component.
pub fn sample_id(path: &Path) -> String {
    path.file_name()
        .map(|s| s.to_string_lossy().into_owned())
        .unwrap_or_else(|| path.to_string_lossy().into_owned())
}

/// Where log lines go: stderr only, never stdout (T40).
pub fn log(msg: impl AsRef<str>) {
    eprintln!("{}", msg.as_ref());
}

/// Load the annotation, then apply the enhancer reduction to the GC windows
/// exactly once (`AGENT_PLAN.md` section 2.6).
///
/// The chromosome table is returned alongside the annotation and must be the
/// **same** table every sample is read into. Chromosome identity in this crate is
/// a `u32` from that one table, so two tables would silently compare unrelated
/// ids as if they were chromosomes.
pub fn load_annotation(dir: &Path, options: &Options) -> Result<(Annotation, ChromTable)> {
    let mut chroms = ChromTable::new();
    let mut annotation = read_annotation(
        dir,
        options.enhancer.as_deref(),
        options.ignore_strand,
        &mut chroms,
    )?;
    if let Some(enhancer) = &annotation.enhancer {
        let reduced =
            reduce_windows_by_enhancer(&annotation.gc_windows, enhancer, options.ignore_strand);
        log(format!(
            "enhancer: {} of {} GC windows retained",
            reduced.len(),
            annotation.gc_windows.len()
        ));
        annotation.gc_windows = reduced;
    }
    Ok((annotation, chroms))
}

/// Drop motifs with no binding sites, as `valid_core_motifs` does.
///
/// A manifest row always carries a matrix on our side, so only the empty-TFBS
/// case can fire here, and an annotation with nothing left is fatal.
///
/// Motifs still on disk are checked by reading only as far as their first data
/// row, so this stays a validation step rather than becoming a second pass over
/// the annotation. Upstream validates before reading any sample and so must we:
/// the alternative is reading 147 samples before reporting that the annotation
/// had no usable motif in it.
pub fn valid_motifs(annotation: &Annotation) -> Result<Vec<usize>> {
    let mut valid = Vec::with_capacity(annotation.motifs.len());
    for (i, motif) in annotation.motifs.iter().enumerate() {
        let empty = match &motif.tfbs {
            Tfbs::Resident(r) => r.is_empty(),
            Tfbs::OnDisk(p) => crate::io::portable::tfbs_file_is_empty(p)?,
        };
        if !empty {
            valid.push(i);
        }
    }
    if valid.len() < annotation.motifs.len() {
        log(format!(
            "Discarding {} motifs due to empty TFBS or missing matrix.",
            annotation.motifs.len() - valid.len()
        ));
    }
    if valid.is_empty() {
        return Err(Error::run("No valid motifs remaining after validation."));
    }
    Ok(valid)
}

/// Everything one sample against one annotation produces, in the shape the
/// reference oracles write. The CLI needs only [`Row`]; the differential tests
/// need the intermediate profiles to compare against `expected_bins.tsv`,
/// `observed_profile.tsv` and `expected_profile.tsv`.
#[derive(Clone, Debug)]
pub struct CaseOutput {
    pub sample: String,
    pub motif: String,
    pub bins: GcBins,
    pub observed: Profile,
    pub expected: Profile,
    pub deviation: Deviation,
}

/// Run one sample against a single-motif annotation and return every intermediate,
/// or upstream's error.
pub fn run_case(
    sample: &Sample,
    annotation: &Annotation,
    options: &Options,
    chroms: &mut ChromTable,
) -> Result<CaseOutput> {
    let methylome = load_sample(sample, options, chroms)?;
    // Sort once per sample, here, rather than in each consumer.
    let sorted = SortedMethylome::new(&methylome.sites);
    let bins = gc_bins(&methylome, annotation, options)?;
    let motif = &annotation.motifs[0];
    let tfbs = resolve_tfbs(motif, chroms)?;
    let width = motif_width_of(&tfbs)?;
    let observed = compute_observed_swept(
        &tfbs,
        width,
        annotation.enhancer.as_deref(),
        &sorted,
        options.ignore_strand,
        &motif.name,
    )?;
    let expected = compute_expectations(&motif.gcfreq, &bins)?;
    let deviation = deviations(&observed, &expected);
    Ok(CaseOutput {
        sample: sample.id(),
        motif: motif.name.clone(),
        bins,
        observed,
        expected,
        deviation,
    })
}

/// Run every sample against the annotation.
///
/// Rows come out ordered by sample (argument order) then motif (manifest order).
///
/// The loop is motif-outer, sample-inner, and binding sites are read one bounded
/// batch at a time rather than all up front. Three things fall out of that shape:
///
/// * **Peak memory does not scale with the annotation.** The 632-motif hg38 set
///   is 263,425,993 intervals, 8.4 GB at 32 bytes each. Only the current batch
///   is resident, so that 8.4 GB is never allocated. What is left is the GC
///   windows and the methylation sites, which the arithmetic genuinely needs.
/// * **The GC windows are released once the bin means exist.** Nothing after
///   [`gc_bins`] reads them, so they are dropped before the motif loop, which is
///   the single largest thing this run can stop holding.
/// * **The annotation is read once, not once per sample.** Motif-outer is what
///   makes that true. The obvious alternative, streaming inside the old
///   sample-outer loop, would re-read every binding site for every sample, and
///   the paper's own use case is 147 samples.
///
/// The cost is that every sample's methylation sites are resident at once. That
/// is 40.4M sites, 1.6 GB, for the whole-genome case; a run over many samples
/// trades annotation memory for sample memory, which is the right way round
/// because sample count is the caller's choice and annotation size is not.
pub fn run(samples: &[Sample], annotation_dir: &Path, options: &Options) -> Result<Vec<Row>> {
    let (mut annotation, mut chroms) = load_annotation(annotation_dir, options)?;

    // Phase 0: validate the motif list before reading a single sample, the way
    // `valid_core_motifs` does upstream. With streaming this costs one line per
    // motif file rather than a full pass; see `tfbs_file_is_empty`.
    let kept = valid_motifs(&annotation)?;
    let n_motifs = annotation.motifs.len();

    // Phase 1: every sample is read and reduced to its GC bin means. The bin
    // means are five numbers per sample; the sites behind them have to stay.
    let mut prepared: Vec<Prepared> = Vec::with_capacity(samples.len());
    for sample in samples {
        let id = sample.id();
        log(format!("Processing {id}"));
        let methylome = load_sample(sample, options, &mut chroms)?;
        let bins = match gc_bins(&methylome, &annotation, options) {
            Ok(b) => Some(b),
            Err(e) if options.keep_going => {
                log(format!("keep-going: {id}: {e}"));
                None
            }
            Err(e) => return Err(e),
        };
        log(format!("Finished processing {id}"));
        prepared.push(Prepared {
            id,
            methylome,
            bins,
        });
    }

    // Phase 2: release the GC windows. From here on nothing reads them.
    let windows_released = annotation.gc_windows.len();
    annotation.gc_windows = Vec::new();
    log(format!(
        "released {} GC windows after computing bin means",
        windows_released
    ));

    // Results are placed by (sample, motif) and flattened at the end, so the
    // batches can be computed in whatever order the pool likes and still come
    // out in manifest order.
    let mut grid: Vec<Option<Row>> = vec![None; prepared.len() * n_motifs];

    // Phase 3: the motifs themselves, streamed in batches and computed in
    // parallel.
    run_motif_phase(
        &kept,
        &prepared,
        &annotation,
        options,
        &mut grid,
        &mut chroms,
    )?;

    let mut rows = Vec::with_capacity(prepared.len() * kept.len());
    for (s, p) in prepared.iter().enumerate() {
        for &m in &kept {
            match grid[s * n_motifs + m].take() {
                Some(mut row) => {
                    row.sample = p.id.clone();
                    rows.push(row);
                }
                // Unreachable: every kept motif ran a batch for every sample,
                // and either produced a row or returned an error. Kept as a
                // guard rather than an `unwrap` so a future change to batching
                // fails loudly instead of silently dropping a row.
                None => {
                    return Err(Error::run(format!(
                        "internal: no result for {} {}",
                        p.id, annotation.motifs[m].name
                    )));
                }
            }
        }
    }
    Ok(rows)
}

/// Stream the motifs in batches, computing each batch against every sample.
///
/// Reading a TFBS file has to intern its chromosome names into the run's one
/// chromosome table, and that table is not shareable, so the reading cannot
/// happen inside the parallel loop. Left there it would also be *serial*: on the
/// whole-genome case, decompressing and parsing 263,425,993 binding-site
/// intervals is about 50 s, and with one batch in hand at a time the other 15
/// threads would sit idle for all of it. Measured, that cost 23% of the wall
/// time.
///
/// So reading happens on its own thread and runs one batch ahead of the pool.
/// The channel holds a single batch, which is all the lookahead needed: the
/// loader blocks only when the consumer is a full batch behind, so the two
/// overlap almost completely without buffering more than one batch of
/// intervals.
fn run_motif_phase(
    kept: &[usize],
    prepared: &[Prepared],
    annotation: &Annotation,
    options: &Options,
    grid: &mut [Option<Row>],
    chroms: &mut ChromTable,
) -> Result<()> {
    let n_motifs = annotation.motifs.len();
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<Vec<(usize, Arc<Vec<Range>>)>>>(1);

    std::thread::scope(|scope| -> Result<()> {
        // `move` is load-bearing: `Sender::send` takes `&self`, so a closure
        // that only borrows the sender leaves it alive in this frame after the
        // loader thread has finished. The channel then never disconnects and
        // `rx.iter()` below waits for a batch that will never come. Owning the
        // sender in the loader drops it when the thread returns.
        let loader = scope.spawn(move || -> Result<()> {
            let mut batch: Vec<(usize, Arc<Vec<Range>>)> = Vec::new();
            let mut batch_sites = 0usize;
            for &i in kept {
                let ranges = match resolve_tfbs(&annotation.motifs[i], chroms) {
                    Ok(r) => r,
                    Err(e) => {
                        // Report through the channel so the consumer stops
                        // waiting, rather than dropping the sender and leaving
                        // it to guess.
                        let _ = tx.send(Err(e));
                        return Ok(());
                    }
                };
                batch_sites += ranges.len();
                batch.push((i, ranges));
                if batch_sites >= TFBS_BATCH_SITES {
                    // A send error means the consumer has stopped, which happens
                    // when a batch failed to compute; the run is already ending.
                    if tx.send(Ok(std::mem::take(&mut batch))).is_err() {
                        return Ok(());
                    }
                    batch_sites = 0;
                }
            }
            if !batch.is_empty() {
                let _ = tx.send(Ok(batch));
            }
            Ok(())
        });

        // Compute each batch as it arrives. `rx` is dropped before the scope
        // joins the loader, so a loader still blocked on a full channel fails
        // its send and returns instead of deadlocking the join.
        let mut compute_result = Ok(());
        for batch in rx.iter() {
            let batch = match batch {
                Ok(b) => b,
                Err(e) => {
                    compute_result = Err(e);
                    break;
                }
            };
            if let Err(e) = run_batch(&batch, prepared, annotation, options, grid, n_motifs) {
                compute_result = Err(e);
                break;
            }
        }
        drop(rx);
        let loaded = loader
            .join()
            .map_err(|_| Error::run("the motif loader thread panicked"))?;
        compute_result?;
        loaded
    })
}

/// Binding sites per batch, in intervals.
///
/// 16M intervals is 512 MB at 32 bytes each, which is small against the GC
/// windows and methylation sites the run already holds, and large enough that a
/// batch holds many motifs -- the whole hg38 set is 263M intervals over 632
/// motifs, so this is roughly 33 batches of ~19 motifs and the pool stays busy.
/// One motif above the budget still becomes a batch of its own; the largest in
/// the hg38 set is 5.2M intervals, well under.
const TFBS_BATCH_SITES: usize = 16_000_000;

/// One sample, reduced to what every motif needs from it.
struct Prepared {
    id: String,
    methylome: Methylome,
    /// `None` when the GC stage failed under `--keep-going`, in which case every
    /// motif for this sample is `NA`.
    bins: Option<GcBins>,
}

/// Compute one batch of motifs against every prepared sample.
///
/// Parallel over the (sample, motif) pairs. The pairs are independent:
/// [`compute_cell`] reads the annotation and the bin means and writes nothing
/// shared, and nothing inside a cell is parallel, so each motif's internal f64
/// reductions are untouched and the numbers are identical for 1 thread and for
/// 16, not merely close. Collecting a `Vec` from `par_iter().map(..)` keeps the
/// input order, and results are placed by index regardless.
fn run_batch(
    batch: &[(usize, Arc<Vec<Range>>)],
    prepared: &[Prepared],
    annotation: &Annotation,
    options: &Options,
    grid: &mut [Option<Row>],
    n_motifs: usize,
) -> Result<()> {
    // (sample, position within this batch); the motif index and its ranges come
    // straight out of `batch`, so the lookup is O(1).
    let tasks: Vec<(usize, usize)> = prepared
        .iter()
        .enumerate()
        .flat_map(|(s, _)| (0..batch.len()).map(move |b| (s, b)))
        .collect();
    let outcomes: Vec<Result<Row>> = tasks
        .par_iter()
        .map(|&(s, b)| {
            let p = &prepared[s];
            let (m, ranges) = &batch[b];
            let motif = &annotation.motifs[*m];
            match &p.bins {
                // The GC stage already failed for this sample; every motif is NA.
                None => Ok(Row {
                    sample: String::new(),
                    motif: motif.name.clone(),
                    deviation: None,
                    expected_deviation: None,
                }),
                Some(bins) => compute_cell(
                    &p.methylome,
                    annotation.enhancer.as_deref(),
                    &motif.name,
                    ranges,
                    &motif.gcfreq,
                    bins,
                    options,
                ),
            }
        })
        .collect();
    for ((s, b), outcome) in tasks.into_iter().zip(outcomes) {
        let p = &prepared[s];
        let (m, _) = &batch[b];
        let motif = &annotation.motifs[*m];
        let cell = match outcome {
            Ok(row) => row,
            Err(e) if options.keep_going => {
                log(format!("keep-going: {} {}: {e}", p.id, motif.name));
                Row {
                    sample: String::new(),
                    motif: motif.name.clone(),
                    deviation: None,
                    expected_deviation: None,
                }
            }
            Err(e) => return Err(e),
        };
        let mut cell = cell;
        cell.sample = p.id.clone();
        grid[s * n_motifs + *m] = Some(cell);
    }
    Ok(())
}

/// The binding sites for one motif, read if they are not already resident.
///
/// Deliberately does not store the result back into the motif: the run visits
/// each motif once, so caching here would only mean the last batch's worth
/// stayed resident for the rest of the run.
pub fn resolve_tfbs(motif: &MotifAnnotation, chroms: &mut ChromTable) -> Result<Arc<Vec<Range>>> {
    match &motif.tfbs {
        Tfbs::Resident(r) => Ok(Arc::clone(r)),
        Tfbs::OnDisk(path) => Ok(Arc::new(crate::io::portable::read_ranges(path, chroms)?)),
    }
}

/// Read one sample, interning its chromosome names into the run's table.
pub fn load_sample(
    sample: &Sample,
    options: &Options,
    chroms: &mut ChromTable,
) -> Result<Methylome> {
    match &sample.format {
        InputFormat::Portable => {
            let sites = read_msites(&sample.path, chroms)?;
            // The portable form has already been through a methylome file, so
            // only the threshold applies here -- but the NaN drop is kept so the
            // two entry points agree on what a site is.
            Ok(Methylome {
                sites: sites
                    .into_iter()
                    .filter(|s| !s.score.is_nan() && s.coverage >= options.cov_threshold)
                    .collect(),
            })
        }
        InputFormat::Methylome(ty) => {
            read_methylome(&sample.path, ty, options.cov_threshold, chroms)
        }
    }
}

/// Convenience for the differential tests: an in-memory annotation plus sites.
pub fn run_in_memory(
    sample_id: &str,
    sites: &[Site],
    annotation: &Annotation,
    options: &Options,
) -> Result<Vec<Row>> {
    let motifs = valid_motifs(annotation)?;
    let methylome = Methylome {
        sites: sites
            .iter()
            .copied()
            .filter(|s| !s.score.is_nan() && s.coverage >= options.cov_threshold)
            .collect(),
    };
    let bins = gc_bins(&methylome, annotation, options)?;
    // This entry point takes an annotation that is already in memory, so
    // `resolve_tfbs` never reaches the table. It is given a local one anyway so
    // that a lazy annotation passed here by mistake still works instead of
    // interning into an id space nothing else shares.
    let mut local_chroms = ChromTable::new();
    let mut rows = Vec::with_capacity(motifs.len());
    for &i in &motifs {
        let tfbs = resolve_tfbs(&annotation.motifs[i], &mut local_chroms)?;
        match compute_cell(
            &methylome,
            annotation.enhancer.as_deref(),
            &annotation.motifs[i].name,
            &tfbs,
            &annotation.motifs[i].gcfreq,
            &bins,
            options,
        ) {
            Ok(mut r) => {
                r.sample = sample_id.to_string();
                rows.push(r);
            }
            Err(e) if options.keep_going => {
                rows.push(Row {
                    sample: sample_id.to_string(),
                    motif: annotation.motifs[i].name.clone(),
                    deviation: None,
                    expected_deviation: None,
                });
                log(format!("keep-going: {sample_id}: {e}"));
            }
            Err(e) => return Err(e),
        }
    }
    Ok(rows)
}

/// GC bin means for one sample, using the (already enhancer-reduced) windows.
///
/// The window index is built once and reused for every motif, which is the point:
/// at genome scale it is millions of entries and building it per motif would cost
/// more than the whole rest of the run.
pub fn gc_bins(
    methylome: &Methylome,
    annotation: &Annotation,
    options: &Options,
) -> Result<GcBins> {
    let index = StartIndex::build(&annotation.gc_windows);
    let sorted = SortedMethylome::new(&methylome.sites);
    bin_means_swept(
        &sorted,
        &annotation.gc_windows,
        &index,
        options.ignore_strand,
    )
}

/// One (sample, motif) cell: the observed profile, the expected profile, and
/// their deviations.
///
/// `Deviation::observed` is `dev_helper(observed profile)` -- upstream's
/// `obs_dev` -- and `Deviation::expected` is `dev_helper(expected profile)`,
/// upstream's `exp_dev`.
fn compute_cell(
    methylome: &Methylome,
    enhancer: Option<&[Range]>,
    motif_name: &str,
    tfbs: &[Range],
    gcfreq: &GcFreq,
    bins: &GcBins,
    options: &Options,
) -> Result<Row> {
    let width = motif_width_of(tfbs)?;
    let observed = compute_observed(
        tfbs,
        width,
        enhancer,
        &methylome.sites,
        options.ignore_strand,
        motif_name,
    )?;
    let expected = compute_expectations(gcfreq, bins)?;
    let d = deviations(&observed, &expected);
    Ok(Row {
        sample: String::new(),
        motif: motif_name.to_string(),
        deviation: d.deviation(),
        expected_deviation: d.expected,
    })
}

/// Wrap an already-loaded annotation for the differential tests.
pub fn annotation_with(
    gc_windows: Vec<crate::model::GcWindow>,
    motifs: Vec<(String, Vec<crate::model::Range>, crate::model::GcFreq)>,
    ignore_strand: bool,
) -> Annotation {
    Annotation {
        gc_windows,
        motifs: motifs
            .into_iter()
            .map(|(name, tfbs, gcfreq)| MotifAnnotation {
                name,
                tfbs: Tfbs::Resident(Arc::new(tfbs)),
                gcfreq: Arc::new(gcfreq),
            })
            .collect(),
        enhancer: None,
        ignore_strand,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::{GcFreq, Range, Strand};

    fn motif(name: &str, n: usize) -> MotifAnnotation {
        MotifAnnotation {
            name: name.to_string(),
            tfbs: Tfbs::Resident(Arc::new(
                (0..n)
                    .map(|i| Range {
                        chr: 0,
                        start: i as i64 * 1000,
                        end: i as i64 * 1000 + 410,
                        strand: Strand::Star,
                    })
                    .collect(),
            )),
            gcfreq: Arc::new(GcFreq::new(1, 2, vec![0.5, 0.5]).unwrap()),
        }
    }

    #[test]
    fn sample_id_is_the_basename() {
        assert_eq!(sample_id(Path::new("/a/b/c.bed")), "c.bed");
        assert_eq!(sample_id(Path::new("c.bed")), "c.bed");
    }

    #[test]
    fn empty_tfbs_motif_is_dropped() {
        let annotation = Annotation {
            gc_windows: Vec::new(),
            motifs: vec![motif("A", 1), motif("EMPTY", 0), motif("B", 2)],
            enhancer: None,
            ignore_strand: true,
        };
        assert_eq!(valid_motifs(&annotation).unwrap(), vec![0, 2]);

        let all_empty = Annotation {
            gc_windows: Vec::new(),
            motifs: vec![motif("EMPTY", 0)],
            enhancer: None,
            ignore_strand: true,
        };
        assert_eq!(
            valid_motifs(&all_empty).unwrap_err().to_string(),
            "No valid motifs remaining after validation."
        );
    }
}

/// One sample's footprint for one motif, as `methyltfr footprint` writes it.
#[derive(Clone, Debug, PartialEq)]
pub struct FootprintResult {
    pub sample: String,
    pub motif: String,
    pub footprint: crate::footprint::Footprint,
}

/// Footprints for the named motifs in every sample.
///
/// Upstream's footprint functions hard-code `ignore.strand = TRUE` in all three
/// places a strand could matter (the enhancer reduction of the GC windows, the
/// bin means and the TFBS hits), so the run is strand-agnostic whatever
/// `options.ignore_strand` says. `motifs` must name at least one motif; output
/// follows manifest order, not argument order, as `run --motif` does.
pub fn run_footprints(
    samples: &[Sample],
    annotation_dir: &Path,
    options: &Options,
    motifs: &[String],
) -> Result<Vec<FootprintResult>> {
    if motifs.is_empty() {
        return Err(Error::run("footprint needs at least one --motif"));
    }
    let options = Options {
        ignore_strand: true,
        ..options.clone()
    };
    let (annotation, mut chroms) = load_annotation(annotation_dir, &options)?;
    for m in motifs {
        if !annotation.motifs.iter().any(|a| &a.name == m) {
            return Err(Error::run(format!("motif '{m}' is not in the annotation")));
        }
    }
    let mut wanted = Vec::new();
    for a in &annotation.motifs {
        if motifs.contains(&a.name) {
            let tfbs = resolve_tfbs(a, &mut chroms)?;
            if tfbs.is_empty() {
                return Err(Error::run(format!(
                    "motif '{}' has no binding sites",
                    a.name
                )));
            }
            wanted.push((a, tfbs));
        }
    }

    let mut out = Vec::new();
    for sample in samples {
        let id = sample.id();
        log(format!("Footprints for {id}"));
        let methylome = load_sample(sample, &options, &mut chroms)?;
        let bins = gc_bins(&methylome, &annotation, &options)?;
        for (a, tfbs) in &wanted {
            let fp = crate::footprint::footprint(
                tfbs,
                &a.gcfreq,
                &bins,
                annotation.enhancer.as_deref(),
                &methylome.sites,
            )?;
            out.push(FootprintResult {
                sample: id.clone(),
                motif: a.name.clone(),
                footprint: fp,
            });
        }
    }
    Ok(out)
}
