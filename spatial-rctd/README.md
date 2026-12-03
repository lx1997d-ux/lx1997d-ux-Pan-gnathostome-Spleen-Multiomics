# Spatial cell-type mapping with RCTD

Install Seurat, Matrix, ggplot2, argparse and spacexr v2.2.1 in R. The
optional scatterpie plots use STdeconvolve. Install the Python packages
with `python -m pip install -r requirements.txt`.

- The scRNA-seq Seurat reference needs raw `RNA` counts, cell-type
  identities and `nCount_RNA`.
- The spatial Seurat object needs raw `Spatial` counts and `x` and `y`
  metadata keyed by spot barcode.
- The spatial H5AD needs the same spot barcodes and coordinates in
  `obsm["X_spatial"]` or `obsm["spatial"]`.

Run from this directory.

```sh
Rscript step1_run_rctd.R -i data/CP.rds -s data/CP_spatial.rds -o results/CP

python step2_space_draw.py --adata data/CP_deal.h5ad --weights results/CP_norm_weights.tsv --show-celltype "T cells,B cells" --out results/CP_overlay
```

Use the cell-type columns in the weights table for `--show-celltype`.
The R step exports spot assignments and normalized weights. The Python
step exports an all-cell-type PDF and a selected overlay. Use
`--reference` for H5AD scale metadata or `--image` for a registered tissue image.
