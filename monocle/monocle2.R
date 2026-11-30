#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(monocle)
    library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) {
    stop("Usage: Rscript monocle2.R <input.rds> <output_directory>")
}
input <- args[1]
out <- args[2]
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Prepare the selected B-cell populations.
obj <- readRDS(input)
obj$celltype <- Idents(obj)
cell_types <- c("Naive_B", "AICDA+B", "MKI67+B")
if (!all(cell_types %in% as.character(Idents(obj)))) {
    stop("The input must contain Naive_B, AICDA+B and MKI67+B identities.")
}
obj <- subset(obj, idents = cell_types)
counts <- if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    GetAssayData(obj, assay = "RNA", layer = "counts")
} else {
    GetAssayData(obj, assay = "RNA", slot = "counts")
}
metadata <- obj[[]][colnames(counts), , drop = FALSE]
if (!"orig.ident" %in% names(metadata) || anyNA(metadata$orig.ident)) {
    stop("Complete orig.ident metadata is required.")
}
features <- data.frame(gene_short_name = rownames(counts), row.names = rownames(counts))
cds <- newCellDataSet(
    counts,
    phenoData = new("AnnotatedDataFrame", data = metadata),
    featureData = new("AnnotatedDataFrame", data = features),
    expressionFamily = negbinomial.size()
)
cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

# Keep the original ordering-gene model formulas for reproducibility.
warning("Original ordering-gene models (~celltype and ~orig.ident) are not generally nested; their likelihood-ratio q-values require methodological review.")
diff_celltype <- differentialGeneTest(
    cds, fullModelFormulaStr = "~celltype", reducedModelFormulaStr = "~orig.ident"
)
ordering_genes <- rownames(subset(diff_celltype, qval < 0.01))
if (!length(ordering_genes)) stop("No ordering genes passed qval < 0.01.")
cds <- setOrderingFilter(cds, ordering_genes)

save_plot <- function(filename, plot, width = 7, height = 7) {
    grDevices::pdf(file.path(out, filename), width = width, height = height)
    on.exit(grDevices::dev.off())
    print(plot)
}

save_heatmap <- function(filename, genes, cores = 1L, width = 7, height = 7) {
    if (length(genes) < 3L) {
        warning("Skipping ", filename, ": fewer than three genes for three clusters.")
        return(invisible(NULL))
    }
    grDevices::pdf(file.path(out, filename), width = width, height = height)
    on.exit(grDevices::dev.off())
    heatmap <- plot_pseudotime_heatmap(
        cds[genes, ], num_clusters = 3, cores = cores,
        show_rownames = TRUE, return_heatmap = TRUE
    )
    grid::grid.newpage()
    grid::grid.draw(heatmap$gtable)
    invisible(heatmap)
}

write_tsv <- function(x, filename, row.names = TRUE) {
    write.table(x, file.path(out, filename), sep = "\t", quote = FALSE,
                row.names = row.names, col.names = if (row.names) NA else TRUE)
}

rank_genes <- function(results, n, significant = FALSE) {
    results <- results[is.finite(results$qval), , drop = FALSE]
    if (significant) results <- results[results$qval < 0.01, , drop = FALSE]
    head(results[order(results$qval), , drop = FALSE], n)
}

save_plot("Plot_ordering_genes.pdf", plot_ordering_genes(cds), width = 15, height = 10)

# Infer a DDRTree trajectory and root it in the state with most naive B cells.
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree")
cds <- orderCells(cds)
naive_counts <- table(pData(cds)$State, pData(cds)$celltype)[, "Naive_B"]
root_state <- as.numeric(names(naive_counts)[which.max(naive_counts)])
cds <- orderCells(cds, root_state = root_state)

save_plot("celltype.pdf", plot_cell_trajectory(cds, color_by = "celltype"), 15, 10)
save_plot("state.pdf", plot_cell_trajectory(cds, color_by = "State"))
save_plot("pseudotime.pdf", plot_cell_trajectory(cds, color_by = "Pseudotime"), 15, 10)
save_plot("density.pdf", ggplot(pData(cds), aes(Pseudotime, colour = celltype, fill = celltype)) +
              geom_density(bw = 0.5, size = 0.5, alpha = 0.5), 8, 5)
save_plot("tree.pdf", plot_complex_cell_trajectory(cds, color_by = "celltype"))

# Visualize cell-type-associated ordering genes.
write_tsv(diff_celltype[ordering_genes, , drop = FALSE], "cluster_de_filter.tsv")
save_heatmap("cluster_pseudotime_heatmap.pdf", ordering_genes)
top6_celltype <- rank_genes(diff_celltype, 6, significant = TRUE)
if (nrow(top6_celltype)) {
    save_plot("cluster_in_pseudotime.pdf",
              plot_genes_in_pseudotime(cds[rownames(top6_celltype), ], color_by = "celltype"))
}

# Identify genes associated with trajectory states.
diff_state <- differentialGeneTest(cds, fullModelFormulaStr = "~State", cores = 8)
top20_state <- rank_genes(diff_state, 20, significant = TRUE)
write_tsv(top20_state, "my_state_de_head20.tsv")
save_heatmap("State_pseudotime_heatmap.pdf", rownames(top20_state))
if (nrow(top20_state)) {
    save_plot("State_in_pseudotime.pdf",
              plot_genes_in_pseudotime(cds[rownames(top20_state), ], color_by = "State"))
}

# Identify genes changing as a function of pseudotime.
diff_pseudotime <- differentialGeneTest(cds, fullModelFormulaStr = "~sm.ns(Pseudotime)", cores = 8)
ranked <- rank_genes(diff_pseudotime, nrow(diff_pseudotime))
result <- ranked[, c("gene_short_name", "pval", "qval"), drop = FALSE]
colnames(result)[1] <- "GeneName"
write_tsv(result, "Monocle_Cluster_Pseudotime.GeneDiffExp.tsv", row.names = FALSE)
write_tsv(head(result, 50), "Monocle_Cluster_Pseudotime.GeneDiffExpFilter.tsv", row.names = FALSE)
if (nrow(ranked)) {
    save_plot("Monocle_Top6_significant_Diff_genes_in_pseudotime.pdf",
              plot_genes_in_pseudotime(cds[rownames(head(ranked, 6)), ]))
}
save_heatmap("Top50_significant_genes_in_pseudotime_heatmap.pdf", rownames(head(ranked, 50)), cores = 8)

saveRDS(cds, file.path(out, "monocle2_trajectory.rds"))
