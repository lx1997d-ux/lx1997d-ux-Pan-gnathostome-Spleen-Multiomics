# B-cell metabolic pathway analysis

Map genes to one-to-one macaque orthologs and score KEGG pathways for
the dot plot in Fig. 8a. Use R with Seurat, scMetabolism, VISION, ggplot2 and
rsvd. [scMetabolism installation](https://github.com/wu-yc/scMetabolism)

Inputs are a Seurat RDS with raw RNA counts and `celltype` labels, a
headerless two-column ortholog map (source gene and macaque gene symbol),
and a text file with one KEGG pathway name per line. Use a tab-delimited
mapping file and append `--header` to the first command if it has column names.

```sh
Rscript step1_map_orthologs.R data/CP_final_B.rds data/Wb_to_Mk.MapGene.one2one.xls results/CP_filter_B.rds
Rscript step2_run_metabolism.R results/CP_filter_B.rds data/GC_B_metabolism results/CP_B_metabolism
```

Run the commands from this directory for each species. If an input already
uses the required macaque gene symbols, start with the scoring command.
The output includes an RDS with metabolic scores and a PDF dot plot.
