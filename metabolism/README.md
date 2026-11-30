# Cross-species B-cell metabolic pathway analysis

This workflow maps source-species genes to one-to-one macaque orthologs,
computes single-cell KEGG metabolic scores, and plots selected pathways
across annotated B-cell subsets. It corresponds to the metabolic pathway
scoring and dot-plot component of Fig. 8A, not the other Fig. 8 panels.

## Setup

Use the R environment from the original analysis, including Seurat,
scMetabolism, VISION, ggplot2, rsvd, and their dependencies. Follow the
[scMetabolism installation instructions](https://github.com/wu-yc/scMetabolism).
The original package versions were not supplied; compatibility with current
package releases has not been verified.

## Inputs

- A Seurat RDS containing raw RNA counts and cell-type labels in `celltype`.
- A two-column tab-delimited one-to-one ortholog mapping: source-species gene
  identifier, macaque ortholog gene symbol. Legacy `.xls` text files are
  accepted. The default is headerless; append `--header` for a header row.
- The original `GC_B_metabolism` text file, with one exact KEGG pathway name
  per line, in the desired plot order. The actual pathway list is not included
  in this code package because it was not supplied.

## Run

```sh
Rscript step1_map_orthologs.R data/CP_final_B.rds data/Wb_to_Mk.MapGene.one2one.xls results/CP_filter_B.rds

Rscript step2_run_metabolism.R results/CP_filter_B.rds data/GC_B_metabolism results/CP_B_metabolism
```

Run these steps for each relevant species, supplying its own input object
and ortholog map. For a reference object already using the required gene
symbols, the scoring step can be run directly.

The scoring step saves the annotated RDS with its metabolic score matrix
and a PDF dot plot. It retains the original KEGG setting, no imputation,
two cores, celltype grouping and `norm = "y"`. VISION is explicitly specified
because it is the documented default of scMetabolism.

## Implementation notes

The scripts explicitly extract raw RNA counts, preserve cell metadata by
barcode, and reject ambiguous one-to-one mappings rather than silently
choosing an ortholog. A classic Seurat RNA assay is created for compatibility
with the original scMetabolism interface. Mapping files are parsed as TSV;
the first record is not discarded unless `--header` is supplied. These input
handling choices should be checked against the original analysis files.
The code was reorganized from the supplied snippets. The original RDS,
ortholog mapping and pathway list were not available for testing, and R was
not available in the current execution environment. The published scores
have therefore not been independently reproduced with this package.
