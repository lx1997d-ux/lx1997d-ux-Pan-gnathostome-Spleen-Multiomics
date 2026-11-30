#!/usr/bin/env Rscript

parser <- argparse::ArgumentParser(description = "Fit RCTD in doublet mode.")
parser$add_argument("-i", "--reference", required = TRUE, help = "Annotated Seurat RDS")
parser$add_argument("-s", "--spatial", required = TRUE, help = "Spatial Seurat RDS")
parser$add_argument("-o", "--output-prefix", required = TRUE)
parser$add_argument("--cores", type = "integer", default = 2L)
parser$add_argument("--scatterpies", action = "store_true",
                    help = "Export optional scatterpie plots")
args <- parser$parse_args()

suppressPackageStartupMessages({
    library(Seurat)
    library(spacexr)
    library(ggplot2)
})

if (args$cores < 1L) stop("--cores must be positive.")
dir.create(dirname(args$output_prefix), recursive = TRUE, showWarnings = FALSE)

get_counts <- function(object, assay) {
    if (utils::packageVersion("SeuratObject") >= "5.0.0") {
        return(GetAssayData(object, assay = assay, layer = "counts"))
    }
    GetAssayData(object, assay = assay, slot = "counts")
}

reference_object <- readRDS(args$reference)
reference_counts <- get_counts(reference_object, "RNA")
reference_ids <- colnames(reference_counts)
cell_types <- factor(Idents(reference_object)[reference_ids])
names(cell_types) <- reference_ids
reference_umi <- setNames(reference_object[[]][reference_ids, "nCount_RNA"], reference_ids)

if (length(reference_umi) != length(reference_ids) ||
    anyNA(cell_types) || anyNA(reference_umi)) {
    stop("Reference RNA counts, active identities and nCount_RNA must cover the same cells.")
}
reference <- Reference(reference_counts, cell_types, reference_umi)

spatial_object <- readRDS(args$spatial)
spatial_counts <- get_counts(spatial_object, "Spatial")
coordinates <- spatial_object[[]][colnames(spatial_counts), c("x", "y"), drop = FALSE]

if (!all(vapply(coordinates, is.numeric, logical(1))) ||
    any(!is.finite(as.matrix(coordinates)))) {
    stop("Spatial metadata must supply finite x and y coordinates for each count barcode.")
}
puck <- SpatialRNA(coordinates, spatial_counts, Matrix::colSums(spatial_counts))

fit <- create.RCTD(
    puck, reference, max_cores = args$cores,
    CELL_MIN_INSTANCE = 5, UMI_min = 10
)
fit <- run.RCTD(fit, doublet_mode = "doublet")

prefix <- args$output_prefix
saveRDS(fit, paste0(prefix, ".RCTD.rds"))
results <- fit@results
write.csv(results$results_df, paste0(prefix, ".RCTD.result.csv"))

weights <- as.data.frame(as.matrix(normalize_weights(results$weights)), check.names = FALSE)
fitted_coordinates <- fit@spatialRNA@coords[, c("x", "y"), drop = FALSE]
coordinate_table <- data.frame(id = rownames(fitted_coordinates), fitted_coordinates)
weight_table <- data.frame(id = rownames(weights), weights, check.names = FALSE)
combined <- merge(coordinate_table, weight_table, by = "id", all = TRUE)
write.table(combined, paste0(prefix, "_norm_weights.tsv"), sep = "\t",
            row.names = FALSE, quote = FALSE)

cell_type_names <- fit@cell_type_info$info[[2]]
plot_dir <- paste0(prefix, "_rctd_plots")
dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
plot_weights_doublet(cell_type_names, fit@spatialRNA, plot_dir,
                     results$weights_doublet, results$results_df)

assigned <- results$results_df
assigned <- assigned[assigned$first_type %in% cell_type_names, , drop = FALSE]
if (nrow(assigned)) {
    first_type <- data.frame(
        id = rownames(assigned),
        fitted_coordinates[rownames(assigned), , drop = FALSE],
        first_type = assigned$first_type
    )
    write.table(first_type, paste0(prefix, "_first_type.tsv"), sep = "\t",
                row.names = FALSE, quote = FALSE)

    palette <- c(
        "dodgerblue2", "#E31A1C", "green4", "#6A3D9A", "#FF7F00", "black", "gold1",
        "skyblue2", "#FB9A99", "palegreen2", "#CAB2D6", "#FDBF6F", "gray70", "khaki2",
        "maroon", "orchid1", "deeppink1", "blue1", "steelblue4", "darkturquoise",
        "green1", "yellow4", "yellow3", "darkorange4", "brown"
    )
    levels_shown <- sort(unique(as.character(first_type$first_type)))
    if (length(levels_shown) > length(palette)) {
        palette <- grDevices::hcl.colors(length(levels_shown))
    }
    first_type$x <- first_type$x - min(first_type$x)
    first_type$y <- first_type$y - min(first_type$y)
    plot <- ggplot(first_type, aes(x, y, color = first_type)) +
        geom_point(size = 3) +
        scale_color_manual(values = palette[seq_along(levels_shown)]) +
        theme_void()
    ggsave(paste0(prefix, "_RCTD_first_type.pdf"), plot, width = 14, height = 10)
}

if (args$scatterpies) {
    plot_rows <- combined[complete.cases(combined), , drop = FALSE]
    if (!nrow(plot_rows)) stop("No spots with coordinates and complete weights for scatterpies.")
    theta <- as.matrix(plot_rows[, names(weights), drop = FALSE])
    positions <- as.matrix(plot_rows[, c("x", "y"), drop = FALSE])
    plot <- STdeconvolve::vizAllTopics(
        theta = theta, pos = positions, r = 22, lwd = 0.05, showLegend = TRUE
    )
    ggsave(paste0(prefix, "_scatterpies.pdf"), plot, width = 12, height = 6)
    ggsave(paste0(prefix, "_scatterpies.png"), plot, width = 12, height = 6, bg = "white")
}
