//! `methyltfr footprint` against methylTFR 0.99.9's own footprint tables.
//!
//! `scripts/gen_footprint_oracle.R` writes `expected/footprint.tsv.gz` for the
//! two BATF fixtures and every differential case, from
//! `methylTFR:::computeFootprint` and `methylTFR:::computeExpectedFootprint` --
//! the two tables `plotExpectedFootprint` and `plotMotifFootprint` draw. Where
//! upstream stops it writes `expected/footprint_error.txt` instead.
//!
//! Positions and hit counts must match exactly; the means are compared at the
//! section 3 tolerance of 1e-10.

mod common;

use std::path::{Path, PathBuf};

use common::{Errors, read_columns, read_text, resolve_case_file};
use methyltfr::pipeline::{InputFormat, Options, Sample, run_footprints};

fn case_dirs() -> Vec<PathBuf> {
    let mut out = vec![common::batf(""), common::batf_1d99721("")];
    let root = common::fixture("differential");
    let mut cases: Vec<PathBuf> = std::fs::read_dir(&root)
        .unwrap()
        .flatten()
        .map(|e| e.path())
        .filter(|p| {
            p.is_dir()
                && p.file_name()
                    .and_then(|s| s.to_str())
                    .is_some_and(|n| n.starts_with("case_"))
        })
        .collect();
    cases.sort();
    out.extend(cases);
    out
}

fn optional(dir: &Path, name: &str) -> Option<PathBuf> {
    [dir.join(name), dir.join(format!("{name}.gz"))]
        .into_iter()
        .find(|p| p.exists())
}

fn first_motif(dir: &Path) -> String {
    let (header, rows) = read_columns(&resolve_case_file(dir, "motifs.tsv"));
    common::col(&header, &rows, "motif")[0].to_string()
}

fn parse(v: &str) -> Option<f64> {
    (v != "NA").then(|| v.parse::<f64>().unwrap())
}

#[test]
fn footprints_match_methyltfr() {
    let mut errors = Errors::new();
    let mut compared = 0usize;
    let mut failing = 0usize;
    for dir in case_dirs() {
        let name = dir.to_string_lossy().into_owned();
        let options = Options {
            ignore_strand: true,
            cov_threshold: 0.0,
            keep_going: false,
            enhancer: optional(&dir, "enhancer.tsv"),
        };
        let sample = Sample {
            path: resolve_case_file(&dir, "msites.tsv"),
            format: InputFormat::Portable,
        };
        let got = run_footprints(&[sample], &dir, &options, &[first_motif(&dir)]);

        let err_path = dir.join("expected/footprint_error.txt");
        if err_path.exists() {
            let want = read_text(&err_path).trim().to_string();
            let e = match got {
                Ok(_) => panic!("{name}: upstream raises \"{want}\" but the port succeeded"),
                Err(e) => e.to_string(),
            };
            let agrees = if want == "non-conformable arguments" {
                e.contains("non-conformable")
            } else {
                e == want
            };
            assert!(agrees, "{name}: upstream says \"{want}\", the port \"{e}\"");
            failing += 1;
            continue;
        }

        let got = got.unwrap_or_else(|e| panic!("{name}: upstream succeeds, port fails: {e}"));
        assert_eq!(got.len(), 1, "{name}: one sample, one motif");
        let fp = &got[0].footprint;

        let (header, rows) = read_columns(&dir.join("expected/footprint.tsv.gz"));
        let ty = common::col(&header, &rows, "type");
        let x = common::col(&header, &rows, "x");
        let n = common::col(&header, &rows, "n");
        let m = common::col(&header, &rows, "avg_methyl");
        let c = common::col(&header, &rows, "avg_cov");

        let obs: Vec<usize> = (0..rows.len()).filter(|&i| ty[i] == "observed").collect();
        let exp: Vec<usize> = (0..rows.len()).filter(|&i| ty[i] == "expected").collect();
        assert_eq!(fp.observed.len(), obs.len(), "{name}: observed positions");
        assert_eq!(fp.expected.len(), exp.len(), "{name}: expected positions");

        for (p, &i) in fp.observed.iter().zip(&obs) {
            assert_eq!(p.x, x[i].parse::<i64>().unwrap(), "{name}: observed x");
            assert_eq!(
                p.n,
                n[i].parse::<u64>().unwrap(),
                "{name}: n at x = {}",
                p.x
            );
            errors.add(
                &format!("{name} obs avg_methyl"),
                p.avg_methyl,
                parse(m[i]).unwrap(),
            );
            errors.add(
                &format!("{name} obs avg_cov"),
                p.avg_cov,
                parse(c[i]).unwrap(),
            );
        }
        for (j, &i) in exp.iter().enumerate() {
            assert_eq!(
                fp.expected.x[j] as i64,
                x[i].parse::<i64>().unwrap(),
                "{name}: expected x"
            );
            errors.add(
                &format!("{name} exp"),
                fp.expected.value[j],
                parse(m[i]).unwrap(),
            );
        }
        compared += 1;
    }
    let (abs, rel) = errors.finish("footprint_vs_r");
    eprintln!(
        "footprint_vs_r: {compared} cases compared, {failing} shared upstream errors, \
         worst abs {abs:.3e}, rel {rel:.3e}"
    );
    assert!(compared >= 170, "only {compared} cases compared");
}
