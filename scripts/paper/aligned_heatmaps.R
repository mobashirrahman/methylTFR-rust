#!/usr/bin/env Rscript

# aligned_heatmaps.R -- the Figure 2D heatmaps of two runs in one layout.
#
#   aligned_heatmaps.R <paper_dir> <out_dir>
#
# Script 06 clusters the rows and columns of each run on its own, so a small
# change in the Z-scores can flip whole branches and the two heatmaps look
# unrelated. Here both runs are drawn with the motifs, the row order and the
# column order of the authors' heatmap. Reads the heatmap_z_<set>.rds files
# that run_author_script.sh makes script 06 save.

suppressPackageStartupMessages({
    library(ComplexHeatmap)
    library(circlize)
    library(grid)
})

args <- commandArgs(trailingOnly = TRUE)
paper <- args[[1]]
out <- args[[2]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Same palette and cell type order as script 06
lim <- 2
cols <- colorRamp2(c(-lim, -1, 0, 1, lim), c("#2B4B9B", "#4EC3E0", "#FFF200", "#F5A623", "#B21212"))
cell_type_colors <- c(
    "Granulocytes" = "#E8A33D", "Monocytes" = "#C2703D", "Macrophages" = "#B5A38A",
    "Dendritic cells" = "#8C6D3F", "T-cells" = "#4FC3D9", "Thymocyte" = "#5B9BD5",
    "B-cells" = "#C2377C", "Plasma" = "#7B1E3D"
)

load_z <- function(impl, set) {
    readRDS(file.path(paper, impl, "github", "tables", paste0("heatmap_z_", set, ".rds")))
}

for (set in c("jaspar2020", "jaspar2020_distal")) {
    a <- load_z("authors", set)
    r <- load_z("rust", set)
    motifs <- a$top
    stopifnot(all(motifs %in% rownames(r$z)), identical(colnames(a$z), colnames(r$z)))
    blocks <- intersect(names(cell_type_colors), unique(a$cell_types))
    split <- factor(a$cell_types, levels = blocks)

    # The authors' clustering, once, from their matrix
    ma <- a$z[motifs, , drop = FALSE]
    row_ord <- hclust(dist(ma), method = "complete")$order
    col_ord <- unlist(lapply(blocks, function(b) {
        idx <- which(a$cell_types == b)
        if (length(idx) < 2) return(idx)
        idx[hclust(dist(t(ma[, idx, drop = FALSE])), method = "complete")$order]
    }))

    shared <- motifs %in% r$top
    labels <- ifelse(shared, motifs, paste0(motifs, "  *"))
    draw_one <- function(z, title) {
        Heatmap(
            z[motifs, , drop = FALSE], name = "methylTFR\nZ-scores", col = cols,
            top_annotation = HeatmapAnnotation(
                `Cell type` = a$cell_types,
                col = list(`Cell type` = cell_type_colors[blocks]),
                annotation_name_gp = gpar(fontsize = 8)
            ),
            column_title = title, column_title_gp = gpar(fontsize = 10),
            row_order = row_ord, column_order = col_ord,
            column_split = split, cluster_column_slices = FALSE,
            cluster_rows = FALSE, cluster_columns = FALSE,
            column_gap = unit(0.8, "mm"),
            row_labels = labels, row_names_side = "right",
            row_names_gp = gpar(fontsize = 7), show_column_names = FALSE,
            heatmap_legend_param = list(direction = "horizontal", at = -lim:lim,
                                        legend_width = unit(4, "cm"),
                                        title_position = "lefttop")
        )
    }
    for (impl in c("authors", "rust")) {
        z <- if (impl == "authors") a$z else r$z
        title <- paste0("Authors' top ", length(motifs), " differential TFs (", set, "), ",
                        if (impl == "authors") "published R" else "Rust",
                        ", authors' order")
        pdf(file.path(out, paste0("heatmap_aligned_", set, "_", impl, ".pdf")), width = 9, height = 11)
        draw(draw_one(z, title), heatmap_legend_side = "bottom",
             annotation_legend_side = "bottom", merge_legend = TRUE)
        dev.off()
    }
    za <- a$z[motifs, ]
    zr <- r$z[motifs, ]
    cat(sprintf("%s: %d/%d shared; z-score r = %.4f; per-motif r median %.3f, min %.3f (%s)\n",
                set, sum(shared), length(motifs), cor(as.vector(za), as.vector(zr)),
                median(pr <- sapply(motifs, function(m) cor(za[m, ], zr[m, ]))),
                min(pr), names(which.min(pr))))
    cat("  only in authors' top:", paste(motifs[!shared], collapse = ", "),
        "| only in Rust's top:", paste(setdiff(r$top, motifs), collapse = ", "), "\n")
}
