# Cross-species single-cell comparisons

Use SAMap to align cell types and Kullback–Leibler divergence (KLD) to compare
cell-type expression profiles between species.

## SAMap

Install NCBI BLAST+ and SAMap 0.3.0 with compatible Python dependencies.
Sankey plots require the SAMap-compatible HoloViews fork.
[SAMap source](https://github.com/atarashansky/SAMap/tree/9b9cee3baade65f17730df89a98560cda3982292)

Use H5AD files with a `celltype` annotation. Match their gene identifiers to
the FASTA identifiers. The commands below run from this directory. Run
reciprocal BLAST for each species pair, then fit and plot the joint model.

```sh
bash map_genes.sh --tr1 data/CP.faa --t1 prot --n1 CP \
  --tr2 data/PA.faa --t2 prot --n2 PA --threads 8 --out results/blast

python samap_analysis.py fit --species CP_MA_PA_XL_GG_MK \
  --h5ad data/h5ad --maps results/blast/maps --out results/samap.pkl

python samap_analysis.py plot --species CP_MA_PA_XL_GG_MK \
  --model results/samap.pkl --out results/samap_plots
```

The species codes are CP (shark), MA (tarpon), PA (lungfish), XL (frog),
GG (chicken) and MK (macaque). The plotting command exports alignment
scores, gene pairs and UMAPs. For a Sankey plot, add `--threshold` with the
alignment-score cutoff and list species in the desired order. Load only
trusted SAMap model files.

## Fold-change and KLD comparisons

Install Seurat, data.table, stringr, ape, tidytree, treeio, dendextend,
phangorn, phytools, ComplexHeatmap, eulerr, ggplot2, circlize, rstatix,
ggpubr, LaplacesDemon and preprocessCore. The KLD and violin commands use
the external `metacell_downstream_functions` helpers, which also load zoo,
scales, RColorBrewer and viridis.
[Reference helper files](https://github.com/sebepedroslab/Stylophora_single_cell_atlas/tree/09960d488295c8ac46584b1725f9f5531efdb0c0/metacell_downstream_functions)

Use annotated Seurat RDS files with raw RNA counts and cell-type identities.
For KLD, provide a headerless, tab-delimited, two-column one-to-one
ortholog table in the species order shown in the command.

```sh
Rscript cross_species_fc_kld.R fc data/CP_B.rds CP results/CP_FC.tsv
Rscript cross_species_fc_kld.R fc data/MK_B.rds MK results/MK_FC.tsv

Rscript cross_species_fc_kld.R kld CP MK results/CP_FC.tsv results/MK_FC.tsv \
  data/CP_MK_one2one.tsv path/to/metacell_downstream_functions results/CP_MK 0.80

Rscript cross_species_fc_kld.R violin results/CP_MK/CP_MK_merged_FC.tsv \
  'CP_GC-like,MK_GC' CP MK path/to/metacell_downstream_functions results/CP_MK_violin
```

Replace the example cell-type labels with columns from the merged table.
The KLD command exports merged fold changes, distances and Circos plots.
The violin command exports plotted values and paired sign-test results.
The manuscript Methods describe a paired Wilcoxon signed-rank test, so
check the statistical method before using the exported significance values.
