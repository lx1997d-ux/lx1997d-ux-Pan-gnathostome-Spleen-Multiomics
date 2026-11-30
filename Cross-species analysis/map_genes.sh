#!/usr/bin/env bash
set -euo pipefail

usage() {
    cat <<'HELP'
Usage: bash map_genes.sh --tr1 FASTA --t1 prot|nucl --n1 ID \
                         --tr2 FASTA --t2 prot|nucl --n2 ID \
                         [--threads 8] [--out results/blast]
Species IDs must match the SAMap species keys. Use prot for both inputs
for the proteome comparison described in the manuscript.
HELP
}
threads=8
out=results/blast
tr1= tr2= t1= t2= n1= n2=
while (( $# )); do
    case "$1" in
        -h|--help) usage; exit 0 ;;
        --tr1|--tr2|--t1|--t2|--n1|--n2|--threads|--out)
            [[ $# -ge 2 && -n "$2" ]] || { echo "Missing value for $1" >&2; exit 1; }
            printf -v "${1#--}" '%s' "$2"; shift 2 ;;
        *) echo "Unknown option: $1" >&2; exit 1 ;;
    esac
done
[[ -f "$tr1" && -f "$tr2" ]] || { echo 'Both FASTA files are required.' >&2; exit 1; }
[[ "$n1" =~ ^[A-Za-z0-9]{2}$ && "$n2" =~ ^[A-Za-z0-9]{2}$ && "$n1" != "$n2" ]] || {
    echo 'Use distinct two-character species IDs.' >&2; exit 1;
}
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid thread count.' >&2; exit 1; }
case "$t1:$t2" in
    prot:prot) forward=blastp; reverse=blastp ;;
    nucl:nucl) forward=tblastx; reverse=tblastx ;;
    nucl:prot) forward=blastx; reverse=tblastn ;;
    prot:nucl) forward=tblastn; reverse=blastx ;;
    *) echo 'Invalid FASTA type; use prot or nucl.' >&2; exit 1 ;;
esac
for tool in makeblastdb "$forward" "$reverse"; do command -v "$tool" >/dev/null || { echo "Missing $tool" >&2; exit 1; }; done
# Store raw hits separately from the filtered SAMap input.
# Canonical pair directory names prevent reverse-order duplicates.
if [[ "$n1" < "$n2" ]]; then pair="$n1$n2"; else pair="$n2$n1"; fi
mkdir -p "$out/db/$pair" "$out/raw/$pair" "$out/maps/$pair"
db1="$out/db/$pair/$n1"
db2="$out/db/$pair/$n2"
makeblastdb -in "$tr1" -dbtype "$t1" -out "$db1"
makeblastdb -in "$tr2" -dbtype "$t2" -out "$db2"
raw1="$out/raw/$pair/${n1}_to_${n2}.txt"
raw2="$out/raw/$pair/${n2}_to_${n1}.txt"
"$forward" -query "$tr1" -db "$db2" -outfmt 6 -out "$raw1" -num_threads "$threads" -max_hsps 1 -evalue 1e-6
"$reverse" -query "$tr2" -db "$db1" -outfmt 6 -out "$raw2" -num_threads "$threads" -max_hsps 1 -evalue 1e-6
# BLAST format 6: percent identity is column 3; E-value is column 11.
for f in "$raw1" "$raw2"; do
    awk 'BEGIN {FS=OFS="\t"} NF==12 && $3>30 && $11<1e-6' "$f" > "$out/maps/$pair/$(basename "$f")"
done
