# Pan-gnathostome spleen multi-omics analysis

Analysis scripts for selected figures from the comparative spleen study.
Each workflow documents the input objects and software it uses.

| Workflow | Entry point | Scope |
| --- | --- | --- |
| Single-cell analysis | `Single_cell_analysis/single_cell_analysis_plotting.R` | Seurat analysis and plotting, including the sample-level cell proportions and Welch tests for Fig. 5e. |
| Cross-species comparison | [Cross-species workflow](Cross-species%20analysis/README.md) | Reciprocal gene mapping, SAMap embedding and alignment scores, KLD comparisons, and shared-gene fold changes. |
| Spatial mapping | [Spatial RCTD workflow](spatial-rctd/README.md) | RCTD deconvolution and visualization of inferred cell-type abundances. |
| Pseudotime | [Monocle 2 workflow](monocle/README.md) | B-cell trajectory inference. |
| Metabolism | [Metabolism workflow](metabolism/README.md) | Ortholog mapping, KEGG pathway scoring and the dot-plot component of Fig. 8A. |
| IGH repertoire | [IGH workflow](IGH_verified_analysis/README.md) | Reconstruction of reported analyses for Fig. 7 and Supplementary Fig. 12a–e. |

## Data inputs

The manuscript reports newly generated scRNA-seq data under accession
`CNP0007857` and Stereo-seq data under accession `STT0000158`. Workflows
starting from processed Seurat or AnnData objects describe the required
assays, metadata and filenames in their usage notes. Supply those processed
objects before running the associated scripts.

The [IGH workflow](IGH_verified_analysis/README.md) reads the lungfish
repertoire workbook `Data 11. IGH repertoire sequencing data.xlsx`
and generates the plots, value tables and numerical check report.

### Source Data

The manuscript's `Source_data.xlsx` workbook contains the plotted values
and is supplied separately from the analysis code.

| Figure | Worksheet(s) | Contents |
| --- | --- | --- |
| Fig. 5e | `Fig5e` | Per-sample B-cell subset proportions. `Sleep` denotes aestivation. |
| Fig. 6b | `Fig6b LA area`, `Fig6b Nuclear density` | Lymphoid aggregate areas and nuclear counts, with sample identifiers. |
| Fig. 6b, c | `Fig 6b,c Gene density` | AICDA, PCNA and CD3E counts and areas by sample and region of interest. |
| Fig. 7a | `Fig 7a nodes`, `Fig 7a edges` | CDR3 network nodes and edges by sample. |
| Fig. 7b–g | `Fig 7b` through `Fig 7g` | Network summaries, shared CDR3 counts and abundances, and V-region variation and alignment values. |

The Fig. 5e script starts from a Seurat object. The repertoire script starts
from Supplementary Data 11. The corresponding Source Data sheets can be
used to check the outputs of those workflows.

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

## Fig. 5e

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
