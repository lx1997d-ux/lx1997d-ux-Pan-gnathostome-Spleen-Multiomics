#!/usr/bin/env Rscript

suppressPackageStartupMessages(library(Seurat))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(3L, 4L) || (length(args) == 4L && args[4] != "--header")) {
    stop("Usage: Rscript step1_map_orthologs.R INPUT.rds MAPPING.tsv OUTPUT.rds [--header]")
}

# Mapping columns: source-species gene, macaque ortholog gene symbol.
# The original .xls mapping is a tab-delimited text file.
object <- readRDS(args[1])
mapping <- read.delim(args[2], header = length(args) == 4L,
                      colClasses = "character", check.names = FALSE,
                      quote = "", comment.char = "")
if (ncol(mapping) != 2L) stop("Expected a two-column ortholog mapping table.")
names(mapping) <- c("source_gene", "macaque_gene")

if (anyNA(mapping) || any(!nzchar(mapping$source_gene)) ||
    any(!nzchar(mapping$macaque_gene))) {
    stop("The mapping contains missing or empty gene identifiers.")
}

# Extract raw RNA counts explicitly for metabolic scoring.
counts <- if (packageVersion("SeuratObject") >= "5.0.0") {
    GetAssayData(object, assay = "RNA", layer = "counts")
} else {
    GetAssayData(object, assay = "RNA", slot = "counts")
}

mapping <- unique(mapping[mapping$source_gene %in% rownames(counts), , drop = FALSE])
if (!nrow(mapping)) stop("No orthologs matched the RNA count matrix.")
if (anyDuplicated(mapping$source_gene) || anyDuplicated(mapping$macaque_gene)) {
    stop("Matched orthologs must be one-to-one; check the mapping table.")
}

matched <- rownames(counts)[rownames(counts) %in% mapping$source_gene]
expression <- counts[matched, , drop = FALSE]
rownames(expression) <- mapping$macaque_gene[match(matched, mapping$source_gene)]

metadata <- object[[]]
if (!all(colnames(expression) %in% rownames(metadata))) {
    stop("Cell metadata do not match the RNA count matrix.")
}
metadata <- metadata[colnames(expression), , drop = FALSE]

# Use a classic RNA assay for compatibility with scMetabolism.
options(Seurat.object.assay.version = "v3")
mapped <- CreateSeuratObject(counts = expression, meta.data = metadata,
                             min.cells = 0, min.features = 0)
if (!identical(colnames(mapped), colnames(expression))) stop("Cell order changed.")
if (!identical(rownames(mapped), rownames(expression))) stop("Gene identifiers changed during object creation.")

dir.create(dirname(args[3]), recursive = TRUE, showWarnings = FALSE)
saveRDS(mapped, args[3])
message("Retained ", nrow(mapped), " mapped genes and ", ncol(mapped), " cells.")
