# Lungfish IGH repertoire analysis (verified reconstruction)

The script reads the six `*_H-full` worksheets of `Data 11. IGH repertoire sequencing data.xlsx` directly. It does not require raw sequencing reads or germline sequences. The workbook is not modified. Use Python 3.11 or later. Run the commands below from the repository root, with the workbook in the working directory or its path supplied explicitly.

```bash
python -m pip install -r IGH_verified_analysis/requirements.txt
python IGH_verified_analysis/IGH_verified_analysis.py "Data 11. IGH repertoire sequencing data.xlsx" --out IGH_results
```

Outputs: vector PDF figures, sample-level and sequence-level CSV tables, and `reference_checks.csv`. The script stops with an error if a numerical reference check fails. The published values are only used for independent validation, not as plot inputs.

The `Fig 7a nodes` and `Fig 7a edges` worksheets in the manuscript's
`Source_data.xlsx` correspond to `Fig7A_nodes.csv` and `Fig7A_edges.csv`.
The remaining Fig. 7 worksheets give the comparison values for panels b–g.
In panel d, the script includes the top-750 comparison provided in the workbook.

## Reproduced analyses

- **Fig. 7a–c**: same-length CDR3 sequences connected at Levenshtein distance 1–2, using top 1,000 original clone records as seeds and the entire repertoire as candidate neighbors. Panel b averages over seed records (including repeated CDR3s); panel c uses V/J-matched seed-incident components containing at least five distinct sequences.
- **Fig. 7d–e**: aggregate counts by identical nucleotide CDR3 within each fish; rank unique sequences; compute three-way intersections within groups and their union. Heatmap colors represent relative abundance with absent sequences masked. “Group-only” means shared by all three fish in that group, but not by all three in the other group.
- **Fig. 7f**: group by IGHV and identical nucleotide CDR3. Compare complete CDR1, FR2, CDR2 and FR3 regions of equal individual lengths against the most abundant aggregated four-region variant. Require at least two comparable vendor records. Exclude variants with >5 nucleotide differences. Compute unique-variant and count-weighted rates per 1,000 nt within each set, then average within each fish and across the three fish per group.
- **Fig. 7g**: exact representative sets recovered from Immunized-SP3, including the six-difference IGHV012 variant for display only; the quantitative Fig. 7f cutoff remains <=5. The two displayed sets are not independent evidence of SHM or selection.
- **Supplementary Fig. 12a**: Shannon entropy (natural logarithm) and 1 minus Pielou evenness, using individual clone records. The calculated means and individual values agree visually with the reference figure; exact unrounded reference values were not supplied.
- **Supplementary Fig. 12b**: unique nucleotide CDR3 rank-abundance curves; rank 101–1,000 abundance uses original clone records, averaged across fish.
- **Supplementary Fig. 12c**: mean number of original clone records at or above each abundance threshold.
- **Supplementary Fig. 12d–e**: Clone.Count-weighted Wu–Kabat coefficients for the 963 complete IGHV015 records from Immunized-SP1 with region lengths 29/8/17/8/37 aa; summarize 99 positions across five regions.

## Validation and scope

The actual supplied workbook was run end to end. All 60 checks passed (59 figure/manuscript numerical checks at the reported precision plus one internal complete-record count check). A run writes `reference_checks.csv` and `input_qc.csv` to the output directory. All 14 individual PDF outputs were produced. Supplementary Fig. 12b and Fig. 7g each produce two separate PDF files. Fig. 7a layout and Fig. 7e heatmap row ordering are deterministic reconstructions; original layout coordinates and exact graphic styling were not recovered. The code reproduces verified analysis values, not the original Illustrator composition. Supplementary Fig. 12f is excluded because the original germline consensus and mutation classification procedure were not provided. No R/S calculation or inferred germline is included.
