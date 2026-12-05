//! Motif footprints: the per-position profiles behind upstream's
//! `plotExpectedFootprint` and `plotMotifFootprint`.
//!
//! Upstream draws a footprint from two tables:
//!
//! * `computeFootprint`: the same hits as the observed deviation profile -- TFBS
//!   resized about their centres to `W` (first TFBS width + 130), optionally
//!   reduced to those overlapping the enhancer, every `(site, TFBS)` *within*
//!   pair one hit at `x = site.start - midpoint` -- grouped by `x` into
//!   `n = .N`, `avg_methyl = mean(score)` and `avg_cov = mean(coverage)`.
//! * `computeExpectedFootprint`: the GC windows reduced by the enhancer, the bin
//!   means over them, and `computeExpectations`, i.e. exactly the expected
//!   profile the deviation uses.
//!
//! Both upstream functions hard-code `ignore.strand = TRUE`, whatever the run
//! used for its deviations, so this module takes no strand option.
//!
//! Two differences from upstream, neither of which changes a value:
//!
//! * Observed rows come out in ascending `x`. `data.table`'s `by = x` keeps
//!   first-appearance order, which depends on the order of the input sites.
//! * No hits gives an empty observed table rather than upstream's zero-row
//!   `data.table` and its `max()` warning. Upstream does not stop there either.

use std::collections::BTreeMap;

use crate::error::Result;
use crate::expected::{Profile, compute_expectations};
use crate::gc::GcBins;
use crate::intervals::{Query, StartIndex, resize_center, subset_by_overlaps};
use crate::model::{GcFreq, Range, Site};

/// One position of an observed footprint.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ObservedPoint {
    pub x: i64,
    /// `.N`: hits at this position.
    pub n: u64,
    /// `mean(score)` over those hits.
    pub avg_methyl: f64,
    /// `mean(coverage)` over those hits.
    pub avg_cov: f64,
}

/// The two halves of a footprint for one motif and one methylome.
#[derive(Clone, Debug, PartialEq)]
pub struct Footprint {
    pub observed: Vec<ObservedPoint>,
    pub expected: Profile,
}

/// `computeFootprint(motif, tf_bindsites, msites, enhancer)`.
///
/// `tfbs` must be non-empty: `W` comes from its first range, as upstream's
/// `width(tfbs)[1]` does.
pub fn observed_footprint(
    tfbs: &[Range],
    enhancer: Option<&[Range]>,
    sites: &[Site],
) -> Result<Vec<ObservedPoint>> {
    let width = crate::deviation::motif_width_of(tfbs)?;
    let resized = resize_center(tfbs, width);
    let filtered: Vec<Range> = match enhancer {
        None => resized,
        Some(e) => {
            let keep = subset_by_overlaps(&resized, e, true);
            resized
                .into_iter()
                .zip(keep)
                .filter_map(|(r, k)| k.then_some(r))
                .collect()
        }
    };

    let index = StartIndex::build(&filtered);
    // (hits, sum of scores, sum of coverages) per position.
    let mut acc: BTreeMap<i64, (u64, f64, f64)> = BTreeMap::new();
    for s in sites {
        for t in index.within_uniform(&filtered, Query::from_site(s, true), width) {
            let tfbs = filtered[t];
            let x = s.start - crate::rmath::midpoint(tfbs.start, tfbs.end);
            let e = acc.entry(x).or_insert((0, 0.0, 0.0));
            e.0 += 1;
            e.1 += s.score;
            e.2 += s.coverage;
        }
    }

    Ok(acc
        .into_iter()
        .map(|(x, (n, sm, sc))| ObservedPoint {
            x,
            n,
            avg_methyl: sm / n as f64,
            avg_cov: sc / n as f64,
        })
        .collect())
}

/// Both halves of the footprint. `bins` must already be the bin means over the
/// enhancer-reduced GC windows, which is what the run computes per sample.
pub fn footprint(
    tfbs: &[Range],
    gcfreq: &GcFreq,
    bins: &GcBins,
    enhancer: Option<&[Range]>,
    sites: &[Site],
) -> Result<Footprint> {
    Ok(Footprint {
        observed: observed_footprint(tfbs, enhancer, sites)?,
        expected: compute_expectations(gcfreq, bins)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::model::Strand;

    fn site(start: i64, strand: Strand, score: f64, coverage: f64) -> Site {
        Site {
            chr: 0,
            start,
            end: start + 1,
            strand,
            score,
            coverage,
        }
    }

    fn tfbs(start: i64, end: i64, strand: Strand) -> Range {
        Range {
            chr: 0,
            start,
            end,
            strand,
        }
    }

    #[test]
    fn hits_are_grouped_by_position() {
        // Width 411 -> W = 541, resized to 935..1475, midpoint 1205.
        let t = vec![tfbs(1000, 1410, Strand::Star)];
        let sites = vec![
            site(1200, Strand::Plus, 1.0, 4.0),
            site(1200, Strand::Minus, 0.5, 10.0),
            site(1210, Strand::Plus, 0.25, 2.0),
        ];
        let obs = observed_footprint(&t, None, &sites).unwrap();
        assert_eq!(
            obs,
            vec![
                ObservedPoint {
                    x: -5,
                    n: 2,
                    avg_methyl: 0.75,
                    avg_cov: 7.0
                },
                ObservedPoint {
                    x: 5,
                    n: 1,
                    avg_methyl: 0.25,
                    avg_cov: 2.0
                },
            ]
        );
    }

    #[test]
    fn strand_is_always_ignored() {
        // A "+" TFBS still collects a "-" site: upstream hard-codes
        // ignore.strand = TRUE here.
        let t = vec![tfbs(1000, 1410, Strand::Plus)];
        let sites = vec![site(1200, Strand::Minus, 1.0, 1.0)];
        assert_eq!(observed_footprint(&t, None, &sites).unwrap().len(), 1);
    }

    #[test]
    fn enhancer_filters_the_resized_tfbs() {
        // The original TFBS ends at 1410, but the resized one reaches 1475, so an
        // enhancer at 1450..1460 keeps it.
        let t = vec![tfbs(1000, 1410, Strand::Star)];
        let e = vec![tfbs(1450, 1460, Strand::Star)];
        let sites = vec![site(1200, Strand::Star, 1.0, 1.0)];
        assert_eq!(observed_footprint(&t, Some(&e), &sites).unwrap().len(), 1);
        let far = vec![tfbs(5000, 5010, Strand::Star)];
        assert!(
            observed_footprint(&t, Some(&far), &sites)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn no_hits_is_empty_not_an_error() {
        let t = vec![tfbs(1000, 1410, Strand::Star)];
        let sites = vec![site(5, Strand::Star, 1.0, 1.0)];
        assert!(observed_footprint(&t, None, &sites).unwrap().is_empty());
    }
}
