# shim.R -- sourced into the authors' figure scripts by run_author_script.sh,
# right after their library() block. It replaces only what lived on the
# authors' cluster; every statistic and plot is still the authors' own code.
#
#   PAPER_RDS_DIR          the Zenodo 22206980 .rds files
#   PAPER_REGIONS_DIR      <name>.bin/.rows.txt/.cols.txt from
#                          scripts/blueprint_region_means.py
#   PAPER_FOOTPRINT_MOTIFS comma-separated motifs to keep (optional)
#   PAPER_FOOTPRINT_CSV    `methyltfr footprint` output (optional). When set,
#                          plotExpectedFootprint returns the Rust profiles
#                          instead of computing them in R.

.paper_rds <- function(name) {
    readRDS(file.path(Sys.getenv("PAPER_RDS_DIR"), name))
}

.paper_motifs <- function() {
    m <- Sys.getenv("PAPER_FOOTPRINT_MOTIFS", "")
    if (nzchar(m)) strsplit(m, ",", fixed = TRUE)[[1]] else NULL
}

# methylTFRAnnotationHg38 accessors, from the same files AnnotationHub serves.
getTFbindsites <- function(motifSet = "jaspar2020") {
    x <- .paper_rds(paste0(motifSet, "_tf_bindsites.rds"))
    keep <- .paper_motifs()
    if (!is.null(keep)) x <- x[names(x) %in% keep]
    x
}
getGCfreq <- function(motifSet = "jaspar2020") {
    .paper_rds(paste0(motifSet, "_motif_gcfreq.rds"))
}
getGenomeGC <- function() .paper_rds("genomewide_GC_hg38.rds")

# RnBeads region matrices (meth(rnb, type = ...)), regions x samples.
paper_region_matrix <- function(name) {
    dir <- Sys.getenv("PAPER_REGIONS_DIR")
    rows <- readLines(file.path(dir, paste0(name, ".rows.txt")))
    cols <- readLines(file.path(dir, paste0(name, ".cols.txt")))
    v <- readBin(file.path(dir, paste0(name, ".bin")), "double",
                 n = length(rows) * length(cols))
    matrix(v, length(rows), length(cols), dimnames = list(rows, cols))
}

if (nzchar(Sys.getenv("PAPER_FOOTPRINT_CSV"))) {
    .paper_fp <- data.table::fread(Sys.getenv("PAPER_FOOTPRINT_CSV"))
    .paper_fp[, group := sub("\\.bed(\\.gz)?$", "", sample)]
    plotExpectedFootprint <- function(motif, tf_bindsites, msites,
                                      sample_name = NULL, gc_dist, gcfreqs,
                                      enhancer = NULL, returnPlotData = FALSE) {
        # Bound to new names: inside [.data.table, `motif` is the column.
        want_motif <- motif
        want_group <- sample_name
        d <- .paper_fp[group == want_group & motif == want_motif]
        if (nrow(d) == 0) stop("no Rust footprint for ", motif, " in ", sample_name)
        df <- data.table::data.table(
            x = as.numeric(d$x),
            avg_methyl = d$avg_methyl,
            type = ifelse(d$type == "observed", "Observed", "Expected")
        )
        # Expected first, as plotExpectedFootprint's rbindlist() orders them.
        df <- rbind(df[type == "Expected"], df[type == "Observed"])
        list(plot = NULL, plotDF = df)
    }
}
