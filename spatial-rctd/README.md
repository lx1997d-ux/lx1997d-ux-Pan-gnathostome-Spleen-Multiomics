# Spatial cell-type mapping with RCTD

This workflow fits RCTD and plots inferred cell-type abundances for the
RCTD-based spatial maps in Figs. 1F, 2B–C, 3C, 4F and S5.

## Setup

Install the R packages `Seurat`, `Matrix`, `ggplot2`, `argparse` and
`spacexr`. The manuscript reports spacexr v2.2.1. Install `STdeconvolve`
if you plan to use `--scatterpies`.

```sh
python -m pip install -r requirements.txt
```

## Inputs

- Reference Seurat RDS with raw counts in `RNA`, active identities containing
  cell-type labels, and per-cell `nCount_RNA`.
- Spatial Seurat RDS with raw counts in `Spatial` and `x` and `y` metadata
  keyed by spot barcode.
- Spatial H5AD with the same spot barcodes and coordinates in
  `obsm["X_spatial"]` or `obsm["spatial"]`. The plotting script also accepts
  the original tab-delimited `.xls` weight export.
- Optional registered tissue image (`--image`) or H5AD containing the
  original spatial scale metadata (`--reference`).

The study reports scRNA-seq accession `CNP0007857` and Stereo-seq
accession `STT0000158`. The commands below start from processed objects.

## Run

```sh
Rscript step1_run_rctd.R -i data/CP.rds -s data/CP_spatial.rds -o results/CP

python step2_space_draw.py --adata data/CP_deal.h5ad --weights results/CP_norm_weights.tsv --show-celltype "T cells,B cells" --out results/CP_overlay
```

Replace the example labels with the exact cell-type column names in the
weights table. The R step saves the fitted object, the assignment table,
normalized weights and summary plots. The Python step matches spots by
barcode and saves an all-cell-type PDF and a selected-cell-type overlay.
The overlay is a PDF by default and a PNG when `--image` is supplied.

Use `--reference data/reference.h5ad` to reuse the original scale metadata.
The fallback scale factor and spot diameter are `1` and `0.5`, respectively.
Adjust these using `--scale` and `--spot-diameter` when appropriate.
