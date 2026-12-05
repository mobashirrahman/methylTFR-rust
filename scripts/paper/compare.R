#!/usr/bin/env Rscript

# compare.R -- the numbers behind the figure comparison.
#
#   compare.R <work_dir> <out_dir>
#
# <work_dir> is the reproduce_blueprint.sh work directory, with paper/authors
# and paper/rust staged and their figure scripts run. Writes TSVs and a
# summary.json to <out_dir>:
#
#   parity_same_input.tsv   R methylTFR 0.99.9 against Rust on identical
#                           converted inputs (the R subset): the port itself
#   matrix_agreement.tsv    Rust on the public data against the authors'
#                           published R matrices: port + preprocessing
#   per_motif.tsv           per-motif correlation across samples, same pair
#   pca.tsv                 variance explained and Procrustes agreement of
#                           the sample coordinates (Figure 2B, S1A)
#   rf_accuracy.tsv         the random forest accuracies of script 03 (2C)
#   top_motifs.tsv          overlap of the 50-motif heatmap set (2D) and the
#                           variability ranking (S2A)
#   footprint_parity.tsv    R against Rust footprints on the merged groups

suppressPackageStartupMessages({
    library(methylTFR)
    library(SummarizedExperiment)
    library(data.table)
})

args <- commandArgs(trailingOnly = TRUE)
work <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
paper <- file.path(work, "paper")
sets <- c(genome = "jaspar2020", distal = "jaspar2020_distal")

load_obj <- function(impl, set) {
    readRDS(file.path(paper, impl, "analysis", "mTFR_devs_230826",
                      paste0(set, "_deviations.RDS")))
}
summary <- list()

# --- 1. the port: same inputs ---------------------------------------------
read_rust_runs <- function(key) {
    files <- list.files(file.path(work, "runs", "rust", key), "^batch_[0-9]+\\.csv$",
                        full.names = TRUE)
    rbindlist(lapply(files, fread))
}
par <- rbindlist(lapply(names(sets), function(key) {
    rust <- read_rust_runs(key)
    rfiles <- list.files(file.path(work, "runs", "r", key), "\\.csv$", full.names = TRUE)
    rbindlist(lapply(rfiles, function(f) {
        r <- fread(f)
        m <- merge(r, rust, by = c("sample", "motif"), suffixes = c(".r", ".rust"))
        stopifnot(nrow(m) == nrow(r))
        d <- abs(m$deviation.r - m$deviation.rust)
        e <- abs(m$expected_deviation.r - m$expected_deviation.rust)
        data.table(
            set = key, sample = unique(r$sample), motifs = nrow(m),
            identical = sum(m$deviation.r == m$deviation.rust &
                            m$expected_deviation.r == m$expected_deviation.rust),
            max_abs_dev = max(d), max_abs_exp = max(e)
        )
    }))
}))
fwrite(par, file.path(out, "parity_same_input.tsv"), sep = "\t")
summary$parity <- list(
    cells = sum(par$motifs), identical = sum(par$identical),
    max_abs = max(par$max_abs_dev, par$max_abs_exp)
)

# --- 2. Rust on public data against the published R matrices --------------
agree <- list()
per_motif <- list()
for (key in names(sets)) {
    a <- load_obj("authors", sets[[key]])
    r <- load_obj("rust", sets[[key]])
    for (assay_name in c("deviations", "expected", "z")) {
        x <- assay(a, assay_name)
        y <- assay(r, assay_name)[rownames(x), colnames(x)]
        per_sample <- vapply(seq_len(ncol(x)), function(j) cor(x[, j], y[, j]), 0)
        agree[[length(agree) + 1]] <- data.table(
            set = key, assay = assay_name,
            pearson = cor(as.vector(x), as.vector(y)),
            spearman = cor(as.vector(x), as.vector(y), method = "spearman"),
            per_sample_min = min(per_sample), per_sample_median = median(per_sample),
            max_abs = max(abs(x - y)), median_abs = median(abs(x - y))
        )
        if (assay_name == "deviations") {
            per_motif[[key]] <- data.table(
                set = key, motif = rownames(x),
                pearson = vapply(seq_len(nrow(x)), function(i) cor(x[i, ], y[i, ]), 0),
                sd_authors = apply(x, 1, sd), sd_rust = apply(y, 1, sd)
            )
        }
    }
}
agree <- rbindlist(agree)
per_motif <- rbindlist(per_motif)
fwrite(agree, file.path(out, "matrix_agreement.tsv"), sep = "\t")
fwrite(per_motif, file.path(out, "per_motif.tsv"), sep = "\t")
summary$agreement <- agree

# --- 3. PCA, as script 03 runs it (centred, unscaled) ----------------------
sannot <- as.data.frame(colData(load_obj("authors", sets[["genome"]])))
keep <- sannot$bedFile[!sannot$cellTypeGroup %in% c("other", "thymocyte")]
procrustes_r <- function(X, Y) {
    X <- scale(X, scale = FALSE)
    Y <- scale(Y, scale = FALSE)
    s <- svd(t(X) %*% Y)
    sum(s$d) / sqrt(sum(X^2) * sum(Y^2))
}
pca <- rbindlist(lapply(names(sets), function(key) {
    pa <- prcomp(t(deviations(load_obj("authors", sets[[key]]))[, keep]), center = TRUE)
    pr <- prcomp(t(deviations(load_obj("rust", sets[[key]]))[, keep]), center = TRUE)
    ve <- function(p) p$sdev^2 / sum(p$sdev^2)
    data.table(
        set = key,
        pc1_authors = ve(pa)[1], pc1_rust = ve(pr)[1],
        pc2_authors = ve(pa)[2], pc2_rust = ve(pr)[2],
        procrustes_pc12 = procrustes_r(pa$x[, 1:2], pr$x[, 1:2]),
        procrustes_pc20 = procrustes_r(pa$x[, 1:20], pr$x[, 1:20])
    )
}))
fwrite(pca, file.path(out, "pca.tsv"), sep = "\t")
summary$pca <- pca

# --- 4. tables written by the authors' scripts -----------------------------
tab <- function(impl, name) {
    f <- file.path(paper, impl, "github", "tables", name)
    if (file.exists(f)) fread(f) else NULL
}
rf <- rbindlist(lapply(c("authors", "rust"), function(impl) {
    x <- tab(impl, "rf_classification_accuracy_pc_5foldcv_20pc.csv")
    if (is.null(x)) return(NULL)
    x[, impl := impl]
}), fill = TRUE)
if (nrow(rf)) fwrite(rf, file.path(out, "rf_accuracy.tsv"), sep = "\t")

top <- list()
for (key in names(sets)) {
    name <- paste0("diff_", sets[[key]], "_allcelltypes.csv")
    a <- tab("authors", name)
    r <- tab("rust", name)
    if (is.null(a) || is.null(r)) next
    ord <- function(d) d[[1]][order(d[[2]])]
    for (n in c(20, 50)) {
        sa <- head(ord(a), n)
        sr <- head(ord(r), n)
        top[[length(top) + 1]] <- data.table(
            what = paste0("differential top ", n), set = key,
            shared = length(intersect(sa, sr)), of = n
        )
    }
}
va <- tab("authors", "variability_jaspar2020_distal_blueprint.csv")
vr <- tab("rust", "variability_jaspar2020_distal_blueprint.csv")
if (!is.null(va) && !is.null(vr)) {
    m <- merge(va, vr, by = names(va)[1], suffixes = c(".a", ".r"))
    vcol <- grep("variab", names(va), value = TRUE)[1]
    top[[length(top) + 1]] <- data.table(
        what = "variability spearman", set = "distal",
        shared = cor(m[[paste0(vcol, ".a")]], m[[paste0(vcol, ".r")]], method = "spearman"),
        of = nrow(m)
    )
    for (n in c(8, 50)) {
        sa <- head(va[[1]][order(-va[[vcol]])], n)
        sr <- head(vr[[1]][order(-vr[[vcol]])], n)
        top[[length(top) + 1]] <- data.table(
            what = paste0("variability top ", n), set = "distal",
            shared = length(intersect(sa, sr)), of = n
        )
    }
}
top <- rbindlist(top)
if (nrow(top)) fwrite(top, file.path(out, "top_motifs.tsv"), sep = "\t")
summary$top <- top

# --- 5. footprints: R against Rust on the same merged groups ---------------
fp_csv <- file.path(work, "paper", "rust_footprints.csv")
cache <- file.path(work, "paper", "msites_merged.rds")
if (file.exists(fp_csv) && file.exists(cache)) {
    rust <- fread(fp_csv)
    rust[, group := sub("\\.bed\\.gz$", "", sample)]
    msites <- readRDS(cache)
    rds <- Sys.getenv("PAPER_RDS_DIR")
    tfbs <- readRDS(file.path(rds, "jaspar2020_tf_bindsites.rds"))
    tfbs <- tfbs[names(tfbs) %in% unique(rust$motif)]
    gcf <- readRDS(file.path(rds, "jaspar2020_distal_motif_gcfreq.rds"))
    gcd <- readRDS(file.path(rds, "genomewide_GC_hg38.rds"))
    enh <- readRDS(file.path(work, "paper", "distal_regions.RDS"))
    fp <- rbindlist(lapply(names(msites), function(g) {
        rbindlist(lapply(names(tfbs), function(m) {
            obs <- methylTFR:::computeFootprint(m, tfbs, msites[[g]], enh)
            exp <- methylTFR:::computeExpectedFootprint(m, gcf, gcd, enh, msites[[g]])
            ro <- rust[group == g & motif == m & type == "observed"]
            re <- rust[group == g & motif == m & type == "expected"]
            mo <- merge(obs, ro, by = "x", suffixes = c(".r", ".rust"))
            data.table(
                group = g, motif = m,
                positions_r = nrow(obs), positions_rust = nrow(ro),
                n_equal = all(mo$n.r == mo$n.rust),
                max_abs_observed = max(abs(mo$avg_methyl.r - mo$avg_methyl.rust)),
                max_abs_expected = max(abs(exp$avg_methyl - re$avg_methyl))
            )
        }))
    }))
    fwrite(fp, file.path(out, "footprint_parity.tsv"), sep = "\t")
    summary$footprints <- list(
        profiles = nrow(fp), positions_match = all(fp$positions_r == fp$positions_rust),
        counts_match = all(fp$n_equal),
        max_abs = max(fp$max_abs_observed, fp$max_abs_expected)
    )
}

jsonlite::write_json(summary, file.path(out, "summary.json"), auto_unbox = TRUE,
                     digits = NA, pretty = TRUE)
print(summary)
