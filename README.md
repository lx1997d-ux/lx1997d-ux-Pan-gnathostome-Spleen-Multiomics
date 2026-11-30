# Pan-gnathostome spleen multi-omics analysis

Analysis scripts for selected figures from the comparative spleen study.
Each workflow documents the input objects and software it uses.

| Workflow | Entry point | Scope |
| --- | --- | --- |
| Single-cell analysis | `Single_cell_analysis/single_cell_analysis_plotting.R` | Seurat analysis and plotting, including the sample-level cell proportions and Welch tests for Fig. 5E. |
| Cross-species comparison | [Cross-species workflow](Cross-species%20analysis/README.md) | Reciprocal gene mapping, SAMap embedding and alignment scores, KLD comparisons, and shared-gene fold changes. |
| Spatial mapping | [Spatial RCTD workflow](spatial-rctd/README.md) | RCTD deconvolution and visualization of inferred cell-type abundances. |
| Pseudotime | [Monocle 2 workflow](monocle/README.md) | B-cell trajectory inference. |
| Metabolism | [Metabolism workflow](metabolism/README.md) | Ortholog mapping, KEGG pathway scoring and the dot-plot component of Fig. 8A. |
| IGH repertoire | [IGH workflow](IGH_verified_analysis/README.md) | Reconstruction of reported analyses for Fig. 7 and Fig. S12A–E. |

## Data inputs

The manuscript reports newly generated scRNA-seq data under accession
`CNP0007857` and Stereo-seq data under accession `STT0000158`. Workflows
starting from processed Seurat or AnnData objects describe the required
assays, metadata and filenames in their usage notes. Supply those processed
objects before running the associated scripts.

The [IGH workflow](IGH_verified_analysis/README.md) reads the lungfish
repertoire workbook supplied as Supplementary Data 12 and generates the
plots, value tables and numerical check report.

## Single-cell analysis dependencies

The single-cell entry point uses Seurat v5, ggplot2 and dplyr. Install the
packages for the modes you run.

| Mode | Additional R packages |
| --- | --- |
| `harmony` | harmony |
| `density` | Nebulosa, scales |
| `average` | ComplexHeatmap |
| `composition`, `harmony` composition plots | scales |
| `sample-proportions` | ggsignif |
| `monocle3` | Monocle 3 (v1.2.9 in the Methods), SeuratWrappers, SummarizedExperiment, igraph, patchwork, pheatmap |

RColorBrewer supplies additional colors when many categories are plotted.
The script lists the arguments for each mode under `--help`.

## Fig. 5E

Run the sample-proportions mode with the annotated lungfish B-cell Seurat
object. The denominator is the total number of profiled B cells per sample.
The example assumes the metadata labels used in the script usage notes.

```sh
Rscript Single_cell_analysis/single_cell_analysis_plotting.R sample-proportions data/B_cells.rds results/fig5e --sample=orig.ident --group=Group --control=Naive --celltype=celltype
```

Use the dataset's actual metadata fields and control label. The script writes
sample-level proportions and two-sided, unpaired Welch tests against the
control group. Set `--targets` to the six actual cell-type labels if the input
contains additional B-cell subsets.

## Scope

Some workflows require study-specific inputs distributed separately.
The cross-species workflow generates SAMap results. The single-cell
plotting workflow takes those results as precomputed reductions. See each
module README for figure coverage, input requirements and validation notes.
