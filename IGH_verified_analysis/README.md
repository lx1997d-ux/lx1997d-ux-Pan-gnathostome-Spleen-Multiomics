# Lungfish IGH repertoire analysis

This workflow generates Fig. 7a–g and Supplementary Fig. 12a–e from the
six sample worksheets in `Data 11. IGH repertoire sequencing data.xlsx`.

## Run

Use Python 3.11 or later. Run these commands from the repository root.

```sh
python -m pip install -r IGH_verified_analysis/requirements.txt
python IGH_verified_analysis/IGH_verified_analysis.py "Data 11. IGH repertoire sequencing data.xlsx" --out IGH_results
```

The output directory contains PDF plots, CSV tables, and the numerical
check report `reference_checks.csv`. The Fig. 7 worksheets in
`Source_data.xlsx` contain the corresponding plotting data. Supplementary
Fig. 12f requires germline consensus sequences and mutation classification
inputs for its replacement-to-silent ratio analysis.
