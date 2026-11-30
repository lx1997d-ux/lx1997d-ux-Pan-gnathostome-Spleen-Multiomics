#!/usr/bin/env Rscript

suppressPackageStartupMessages({
    library(Seurat)
    library(scMetabolism)
    library(ggplot2)
    library(rsvd)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) {
    stop("Usage: Rscript step2_run_metabolism.R INPUT.rds PATHWAYS.txt OUTPUT_PREFIX")
}

object <- readRDS(args[1])
if (!"celltype" %in% colnames(object[[]])) stop("Missing celltype metadata column.")
if (anyNA(object[[]]$celltype)) stop("Missing celltype labels.")
pathways <- readLines(args[2], warn = FALSE)
pathways <- pathways[nzchar(trimws(pathways))]
if (!length(pathways)) stop("The pathway list is empty.")

# VISION is the default method in the original scMetabolism workflow.
scored <- sc.metabolism.Seurat(
    obj = object,
    method = "VISION",
    imputation = FALSE,
    ncores = 2,
    metabolism.type = "KEGG"
)

score <- scored@assays$METABOLISM$score
missing_pathways <- setdiff(pathways, rownames(score))
if (length(missing_pathways)) {
    stop("Pathways absent from score matrix: ", paste(missing_pathways, collapse = ", "))
}

prefix <- args[3]
dir.create(dirname(prefix), recursive = TRUE, showWarnings = FALSE)
saveRDS(scored, paste0(prefix, ".rds"))

pdf(paste0(prefix, "_DotPlot.pdf"))
tryCatch({
    plot <- DotPlot.metabolism(obj = scored, pathway = pathways,
                              phenotype = "celltype", norm = "y")
    if (inherits(plot, c("ggplot", "gg"))) print(plot)
}, finally = dev.off())
