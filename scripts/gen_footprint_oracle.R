#!/usr/bin/env Rscript

# gen_footprint_oracle.R -- Tier A oracle for `methyltfr footprint`.
#
#   usage: gen_footprint_oracle.R <case_dir>...
#
# For every case directory (the BATF fixtures or a differential case) writes
# <case_dir>/expected/footprint.tsv.gz from the real methylTFR 0.99.9:
#
#   methylTFR:::computeFootprint          observed rows: x n avg_methyl avg_cov
#   methylTFR:::computeExpectedFootprint  expected rows: x avg_methyl
#
# These are the two tables plotExpectedFootprint and plotMotifFootprint draw.
# Both functions hard-code ignore.strand = TRUE, so options.tsv is not read.
# Observed rows are written in ascending x; data.table's `by = x` order depends
# on input order and carries no information. When upstream stops, the message
# goes to <case_dir>/expected/footprint_error.txt instead.

source("scripts/reference_common.R")

footprint_case <- function(case_dir) {
    msites_df <- read_fixture(resolve_case_file(case_dir, "msites.tsv"))
    gcdist_df <- read_fixture(resolve_case_file(case_dir, "gc_windows.tsv"))
    motifs_df <- read_fixture(resolve_case_file(case_dir, "motifs.tsv"))
    motif <- motifs_df$motif[[1]]
    manifest_path <- function(p) {
        if (grepl("^(/|[A-Za-z]:)", p)) p else file.path(case_dir, p)
    }
    tfbs_df <- read_portable(manifest_path(motifs_df$tfbs_path[[1]]))
    tfbs_df$start <- as.integer(tfbs_df$start)
    tfbs_df$end <- as.integer(tfbs_df$end)
    gcfreq <- as.matrix(
        read_portable(manifest_path(motifs_df$gcfreq_path[[1]]), header = FALSE)
    )
    storage.mode(gcfreq) <- "double"

    msites <- to_granges(msites_df, list(
        score = as.numeric(msites_df$score),
        coverage = as.integer(msites_df$coverage)
    ))
    gcdist <- to_granges(gcdist_df, list(GC_bin = as.integer(gcdist_df$gc_bin)))
    tf_bindsites <- list()
    tf_bindsites[[motif]] <- to_granges(tfbs_df)
    gcfreqs <- list()
    gcfreqs[[motif]] <- gcfreq

    enhancer <- NULL
    enhancer_path <- case_file_or_null(case_dir, "enhancer.tsv")
    if (!is.null(enhancer_path)) {
        enhancer <- to_granges(read_fixture(enhancer_path))
    }

    obs <- suppressWarnings(
        methylTFR:::computeFootprint(motif, tf_bindsites, msites, enhancer)
    )
    obs <- obs[order(x)]
    exp <- methylTFR:::computeExpectedFootprint(
        motif, gcfreqs, gcdist, enhancer, msites
    )

    out <- file.path(case_dir, "expected")
    dir.create(out, showWarnings = FALSE, recursive = TRUE)
    write_lines_to(c(
        "type\tx\tn\tavg_methyl\tavg_cov",
        if (nrow(obs) > 0) paste(
            "observed", fmt_num(as.integer(obs$x)), fmt_num(obs$n),
            fmt_num(obs$avg_methyl), fmt_num(obs$avg_cov), sep = "\t"
        ),
        paste(
            "expected", fmt_num(as.integer(exp$x)), "NA",
            fmt_num(as.numeric(exp$avg_methyl)), "NA", sep = "\t"
        )
    ), file.path(out, "footprint.tsv.gz"))
    cat(sprintf("%s: %d observed, %d expected rows\n",
        case_dir, nrow(obs), nrow(exp)))
}

for (case_dir in commandArgs(trailingOnly = TRUE)) {
    err <- file.path(case_dir, "expected", "footprint_error.txt")
    if (file.exists(err)) file.remove(err)
    tryCatch(footprint_case(case_dir), error = function(e) {
        dir.create(dirname(err), showWarnings = FALSE, recursive = TRUE)
        writeLines(conditionMessage(e), err)
        cat(sprintf("%s: upstream error: %s\n", case_dir, conditionMessage(e)))
    })
}
