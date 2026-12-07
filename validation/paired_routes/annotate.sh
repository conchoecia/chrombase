#!/usr/bin/env bash
# Search the deposited proteins assigned to the retained FASTA records.
set -euo pipefail
model=$1
proteins=$2
positions=$3
out=$4
mkdir -p "$out"
work=$(mktemp -d "${TMPDIR:-/tmp}/chrombase-hmm.XXXXXX")
trap 'rm -rf "$work"' EXIT
gzip -dc "$proteins" > "$work/proteins.fa"
hmmsearch --incE 1E-5 --tblout "$work/results" --cpu "${SLURM_CPUS_PER_TASK:-4}" \
    --noali --notextw "$model" "$work/proteins.fa" > /dev/null
gzip -c "$work/results" > "$out/annotation.tbl.gz.tmp"
mv "$out/annotation.tbl.gz.tmp" "$out/annotation.tbl.gz"
cp "$positions" "$out/coordinates.tsv.gz"
sha256sum "$model" "$proteins" "$positions" | awk '{n=split($2,a,"/"); print $1, a[n]}' > "$out/annotation.sha256"
