#!/usr/bin/env Rscript

# stage_analysis.R -- lay out one implementation's results the way the
# authors' figure scripts (methylTFR_manuscript/src/blueprint) expect them.
#
#   stage_analysis.R <manuscript_repo> <analysis_dir> authors
#   stage_analysis.R <manuscript_repo> <analysis_dir> rust <runs_dir>
#
# Writes, under <analysis_dir>:
#
#   RnBeads_230826/reports/data_import_data/annotation.csv
#       the sample annotation, taken from the colData of the authors' own
#       deviation object, so both implementations share it row for row
#   mTFR_devs_230826/{jaspar2020,jaspar2020_distal}_deviations.RDS
#       authors: the published objects from data/blueprint
#       rust:    built from <runs_dir>/rust/{genome,distal}/batch_*.csv, with
#                z = methylTFR:::computeRowZScore(deviations) as
#                assemble_core_result() computes it, and the same colData
#
# Columns are named after the authors' bedFile ("Mono_VB_S01B9YA1.bed"); the
# Rust sample id is the converted file's basename ("Mono_VB_S01B9YA1.bed.gz").

suppressPackageStartupMessages({
    library(methylTFR)
    library(SummarizedExperiment)
})

args <- commandArgs(trailingOnly = TRUE)
repo <- args[[1]]
analysis <- args[[2]]
impl <- args[[3]]
runs <- if (length(args) >= 4) args[[4]] else NULL

sets <- c(genome = "jaspar2020", distal = "jaspar2020_distal")
published <- lapply(sets, function(s) {
    readRDS(file.path(repo, "data", "blueprint", paste0(s, "_deviations.RDS")))
})

ann_dir <- file.path(analysis, "RnBeads_230826", "reports", "data_import_data")
dev_dir <- file.path(analysis, "mTFR_devs_230826")
dir.create(ann_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(dev_dir, recursive = TRUE, showWarnings = FALSE)

cd <- colData(published$genome)
write.csv(as.data.frame(cd), file.path(ann_dir, "annotation.csv"), row.names = FALSE)

read_rust <- function(dir) {
    files <- sort(list.files(dir, pattern = "^batch_[0-9]+\\.csv$", full.names = TRUE))
    if (length(files) == 0) stop("no Rust batches in ", dir)
    d <- do.call(rbind, lapply(files, read.csv, stringsAsFactors = FALSE))
    d$column <- sub("\\.gz$", "", d$sample)
    motifs <- unique(d$motif)
    cols <- unique(d$column)
    to_mat <- function(v) {
        m <- matrix(NA_real_, length(motifs), length(cols), dimnames = list(motifs, cols))
        m[cbind(match(d$motif, motifs), match(d$column, cols))] <- v
        m
    }
    list(dev = to_mat(d$deviation), exp = to_mat(d$expected_deviation))
}

for (key in names(sets)) {
    out <- file.path(dev_dir, paste0(sets[[key]], "_deviations.RDS"))
    pub <- published[[key]]
    if (impl == "authors") {
        obj <- pub
    } else if (impl == "rust") {
        r <- read_rust(file.path(runs, "rust", key))
        cols <- colnames(pub)
        missing <- setdiff(cols, colnames(r$dev))
        if (length(missing)) stop(key, ": Rust has no result for ", toString(missing))
        rows <- rownames(pub)
        stopifnot(setequal(rows, rownames(r$dev)))
        dev <- r$dev[rows, cols]
        se <- SummarizedExperiment(
            assays = list(
                deviations = dev,
                z = methylTFR:::computeRowZScore(dev),
                expected = r$exp[rows, cols]
            ),
            colData = colData(pub),
            rowData = rowData(pub)
        )
        obj <- new("methylTFRdeviations", se)
    } else {
        stop("impl must be 'authors' or 'rust'")
    }
    saveRDS(obj, out)
    message(impl, " ", key, ": ", nrow(obj), " motifs x ", ncol(obj), " samples -> ", out)
}
