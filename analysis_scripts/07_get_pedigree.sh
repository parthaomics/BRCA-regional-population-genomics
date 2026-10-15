#!/usr/bin/env bash
set -euo pipefail

cd /mnt/c/BRCA_October26
exec > >(tee logs/07_get_pedigree.log) 2>&1

wget --continue --tries=5 --timeout=90 \
    -O metadata/1000G_phase3_pedigree.ped \
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20200731.ALL.ped"

printf '\n=== Pedigree column names and first records ===\n'
head -n 8 metadata/1000G_phase3_pedigree.ped

printf '\n=== Number of lines ===\n'
wc -l metadata/1000G_phase3_pedigree.ped
