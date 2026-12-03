# Pan-gnathostome spleen multi-omics analysis

Analysis scripts and run instructions for the comparative spleen study.

| Workflow | Guide or entry point |
| --- | --- |
| Single-cell analysis and plotting | [Seurat script](Single_cell_analysis/single_cell_analysis_plotting.R) |
| Cross-species alignment and expression comparisons | [SAMap and KLD](Cross-species%20analysis/README.md) |
| Spatial cell-type mapping | [RCTD](spatial-rctd/README.md) |
| B-cell trajectories | [Monocle 2](monocle/README.md) |
| B-cell metabolic pathway scoring | [scMetabolism](metabolism/README.md) |
| Lungfish IGH repertoire | [IGH analysis](IGH_verified_analysis/README.md) |

## Data

The study's scRNA-seq and Stereo-seq accessions are `CNP0007857` and
`STT0000158`, respectively. The workflow guides specify the processed
objects and metadata used as inputs. The IGH analysis uses
`Data 11. IGH repertoire sequencing data.xlsx`. The accompanying
`Source_data.xlsx` contains plotted values for Figs. 5e, 6b,c and 7a–g.

## Single-cell analysis

Install Seurat v5, ggplot2 and dplyr. Additional packages depend on the mode.

| Mode | Additional R packages |
| --- | --- |
| `harmony` | harmony, scales |
| `density` | Nebulosa, scales |
| `average` | ComplexHeatmap |
| `composition` | scales |
| `sample-proportions` | ggsignif |
| `monocle3` | Monocle 3 v1.2.9, SeuratWrappers, SummarizedExperiment, igraph, patchwork, pheatmap |

RColorBrewer supplies additional colors for plots with many categories.
Run the script with `--help` for the available modes and options.

For Fig. 5e, run from the repository root with the annotated lungfish B-cell
Seurat object.

```sh
Rscript Single_cell_analysis/single_cell_analysis_plotting.R sample-proportions data/B_cells.rds results/fig5e --sample=orig.ident --group=Group --control=Naive --celltype=celltype
```

Set `--targets` to the plotted subsets if the object contains additional
B-cell populations. The script exports per-sample proportions and two-sided,
unpaired Welch tests. Compare the proportions with the `Fig5e` sheet in
`Source_data.xlsx`, where `Sleep` denotes aestivation.
