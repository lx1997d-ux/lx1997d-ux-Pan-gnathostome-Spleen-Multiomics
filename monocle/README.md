# B-cell pseudotime analysis

Run Monocle 2 with Seurat, ggplot2, Biobase and DDRTree. Use a Seurat RDS
with an accessible raw RNA counts layer, `orig.ident` metadata and active
identities containing `Naive_B`, `AICDA+B` and `MKI67+B`.

```sh
Rscript monocle2.R data/B_cells.rds results/monocle2
```

Run from this directory. The outputs include trajectory plots, gene
expression plots, heatmaps, gene tables and the fitted Monocle object.

Ordering genes are selected at `qval < 0.01` using `~celltype` and
`~orig.ident`. These models are generally non-nested, which limits
likelihood-ratio inference. The trajectory uses DDRTree, with the root
state selected by the largest number of naive B cells.
