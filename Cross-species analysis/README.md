# Cross-species single-cell comparisons

This directory consolidates the six original scripts into three analysis scripts.
The SAMap workflow supports the cross-species mapping and alignment-score components
of Figs. 1C, 1E, 2F and S10E. The KLD workflow supports the pairwise
comparisons in Figs. 2G and 3E. The shared-gene violin workflow is retained
from the supplied code. The scripts do not reproduce every graphical panel:
manual figure assembly, the original alignment-score heatmap and hierarchical
clustering script were not among the six files supplied.

## Dependencies

- NCBI BLAST+ (`makeblastdb`, `blastp`; `blastx`, `tblastn`, `tblastx` for optional nucleotide inputs).
- SAMap 0.3.0 ([upstream source](https://github.com/atarashansky/SAMap/tree/9b9cee3baade65f17730df89a98560cda3982292)),
  with a compatible Python environment, `sam-algorithm`, Scanpy, pandas,
  NumPy and Matplotlib. The 0.3.0 source declares legacy numba and h5py
  requirements. Use the original working environment if available.
  Sankey rendering requires the SAMap-compatible HoloViews fork.
- R packages: Seurat, data.table, stringr, ape, tidytree, treeio, dendextend,
  phangorn, phytools, ComplexHeatmap, eulerr, ggplot2, circlize, rstatix,
  ggpubr, LaplacesDemon and preprocessCore. The reference helpers also load
  zoo, scales, RColorBrewer and viridis.
- For KLD and the shared-gene violin, supply the original
  `metacell_downstream_functions` directory. The
  [public reference implementation](https://github.com/sebepedroslab/Stylophora_single_cell_atlas/tree/09960d488295c8ac46584b1725f9f5531efdb0c0/metacell_downstream_functions)
  contains the four helper functions used by this script. The exact
  revision used in the study has not been established.

## SAMap

Use two-character species codes consistent with the FASTA identifiers, H5AD
filenames and the original SAMap setup. The names below are examples from the
provided scripts: CP (shark), MA (tarpon), PA (lungfish), XL (frog), GG
(chicken) and MK (macaque). FASTA sequence identifiers must match the gene
identifiers used for cross-species mapping in the H5AD objects. H5AD files
must contain the original expression data and `celltype` annotation.

1. Run reciprocal BLAST for **every unordered pair of species** (15 pairs for
   six species). The script retains the four original input-type combinations;
   use `prot` for both inputs to reproduce the manuscript's proteome comparison.

```sh
bash map_genes.sh --tr1 data/CP.faa --t1 prot --n1 CP \
                 --tr2 data/PA.faa --t2 prot --n2 PA \
                 --threads 8 --out results/blast
```

Raw BLAST format-6 files are saved separately from the filtered maps. The
search uses `-max_hsps 1` and `-evalue 1e-6`, with explicit downstream filtering
for E-value < 1e-6 and identity > 30%, as specified in the Supplementary
Methods. Filtered maps are in `results/blast/maps/<sorted pair>/`.

2. Fit and save SAMap.

```sh
python samap_analysis.py fit --species CP_MA_PA_XL_GG_MK \
    --h5ad data/h5ad --maps results/blast/maps --out results/samap.pkl
```

3. Export mapping scores, individual and joint UMAPs, and gene pairs.
   Only load a model you generated or obtained from a trusted source.

```sh
python samap_analysis.py plot --species CP_MA_PA_XL_GG_MK \
    --model results/samap.pkl --out results/samap_plots
```

To also generate the Sankey output, append `--threshold "$ALIGN_THR"`
after setting `ALIGN_THR` to the original numeric alignment-score
threshold. The original plotting snippet did not specify this value.

The mapping table uses `get_mapping_scores(..., n_top=0)` and gene-pair
identification retains `thr=0.05`. Sankey links are restricted to adjacent
species in the supplied order. The code checks that mapping scores are
symmetric rather than silently discarding conflicting directional values.
The score table remains unthresholded; the threshold is applied only to the
Sankey links. UMAP PNGs retain 600 dpi with reduced figure dimensions to avoid
excessive memory usage. The original Sankey layout settings are retained.

## Pairwise FC and KLD comparison

1. Generate a fold-change matrix from each annotated Seurat RDS. The active
   identities must be the final cell-type labels; use the original raw RNA
   counts. Multiple Seurat v5 count layers must be joined beforehand if needed.
   The geometric-mean expression calculation, mean-library-size rescaling,
   ideal cell-size cap (1000), regularization (0.05), and median-based fold
   change are retained. The original dense-matrix operation may require
   substantial memory.

```sh
Rscript cross_species_fc_kld.R fc data/CP_B.rds CP results/CP_FC.tsv
Rscript cross_species_fc_kld.R fc data/MK_B.rds MK results/MK_FC.tsv
```

2. Supply the original headerless, two-column, tab-delimited one-to-one
   ortholog table, with the species in the same order as the command, and
   the original helper directory.

```sh
Rscript cross_species_fc_kld.R kld CP MK results/CP_FC.tsv results/MK_FC.tsv \
    data/CP_MK_one2one.tsv path/to/metacell_downstream_functions results/CP_MK 0.80
```

The workflow uses `quant_norm=TRUE`, `one2one=TRUE`, `calcKLD`, and
`csps_plot_chord_diagram` with the original options, including `revert=TRUE`.
The default threshold quantile is 0.80, consistent with the manuscript. The
merged FC matrix, KLD matrix and Circos outputs are saved. The mathematical
implementation of KLD and link ranking is inherited from the external helper
code, not reconstructed from the figure.

3. Run the original shared-gene violin analysis. Replace the cell-type labels
   with actual columns in the merged FC table. The labels below are illustrative.

```sh
Rscript cross_species_fc_kld.R violin results/CP_MK/CP_MK_merged_FC.tsv \
    'CP_GC-like,MK_GC' CP MK path/to/metacell_downstream_functions results/CP_MK_violin
```

The `commonGenes` thresholds are preserved (`feature_in_thrs=1.1`,
`feature_out_thrs=100`, both leakage values 0). FCs are averaged across
background cell types per gene and species. Values are capped at 5 only for
visualization, not statistical testing. The original `rstatix::pairwise_sign_test`
is retained with gene-order alignment and explicit checks for complete gene
pairs. **This is a sign test, not a paired Wilcoxon signed-rank test.** The
Supplementary Methods describe the latter; the actual original output and
statistical method must be verified before reporting or releasing these
p-values. The script prints a warning and names the table `_sign_test.tsv`.
It does not claim to reproduce manuscript-reported significance values.

## Validation and limitations

Python syntax, Bash syntax, mocked BLAST command routing and filtering,
and the adjacent-species link extraction were checked. The R runtime,
BLAST+ binaries, SAMap and its plotting environment, the original FASTA/H5AD/RDS
inputs and the original KLD helper directory were unavailable. Thus no complete
biological-data analysis or numerical comparison with the final figures has
been performed. This package is a cleaned consolidation of supplied code,
not a verified reproduction of the entire cross-species analysis.
