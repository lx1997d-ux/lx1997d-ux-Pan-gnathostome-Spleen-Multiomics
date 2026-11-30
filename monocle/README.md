# B-cell pseudotime analysis with Monocle 2

This script reconstructs a B-cell trajectory from an annotated Seurat object
using Monocle 2 and DDRTree. It includes the original cell-type, trajectory
state and pseudotime-associated gene analyses and their visualizations.

## Setup

Use the original R analysis environment with Seurat, monocle (Monocle 2,
not monocle3), ggplot2 and their dependencies, including Biobase and DDRTree.
The original package versions were not supplied. Seurat v5 objects must
have a single accessible RNA counts layer.

## Input and execution

The input is a Seurat RDS with raw RNA counts, `orig.ident` metadata and
active identities containing `Naive_B`, `AICDA+B` and `MKI67+B`.
The script copies the active identities into `celltype` and selects these
three populations, as in the supplied source.

```sh
Rscript monocle2.R data/B_cells.rds results/monocle2
```

The output directory contains trajectory plots, a pseudotime density plot,
ordering-gene plots, heatmaps, gene-expression curves, tab-delimited DE
tables and the fitted Monocle CellDataSet (`monocle2_trajectory.rds`).

## Original analysis settings

- Negative binomial size expression family.
- Ordering-gene threshold: qval < 0.01; full model `~celltype`, reduced model `~orig.ident`.
- DDRTree with two components; root state selected by the largest number of Naive_B cells.
- Density bandwidth: 0.5; heatmap clusters: 3.
- State-associated genes: qval < 0.01, top 20 ranked by q-value.
- Pseudotime-associated genes: `~sm.ns(Pseudotime)`, top 6 for expression plots and top 50 for heatmaps. As in the original, these rankings do not impose a q-value cutoff.
- Eight cores for the state and pseudotime tests and the top-50 pseudotime heatmap; one core for the other heatmaps.

## Implementation and validation notes

The source ordering-gene models are retained to avoid silently changing the
original analysis. However, `~celltype` and `~orig.ident` are not generally
nested models. The usual likelihood-ratio-test interpretation of their
p-values and q-values is therefore not justified without additional model
checks. If sample identity is intended as an adjustment variable, a nested
comparison would normally use `~orig.ident + celltype` versus `~orig.ident`,
provided the design is estimable. That alternative is not implemented here:
it would require reanalysis and could change the ordering genes and trajectory.

The script aligns metadata by cell barcode, selects the first state in table
order if several states tie for the largest naive B-cell count, explicitly
renders ggplot and heatmap objects into PDFs, skips empty or undersized gene
sets, and uses .tsv extensions for tab-delimited tables. The fitted object is
also saved. Commented-out BEAM and marker-gene analyses are not included.
No random seed was supplied in the original; exact DDRTree coordinates and
state labels may vary with the software environment. The script uses the
provided three cell-type labels, which should not be assumed to match every
trajectory panel in the manuscript.

The original Seurat RDS and the original R environment were not provided.
Rscript is unavailable in the current environment. Neither R syntax parsing
nor end-to-end reproduction of the published results has been performed.
