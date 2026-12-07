#!/usr/bin/env bash
# Project the archived BCnS proteins onto the very same retained records used
# for the deposited annotation and record the exact inputs for both routes.
set -euo pipefail
genome=$1
proteins=$2
annotated_hits=$3
output=$4
mkdir -p "$output"
work=$(mktemp -d "${TMPDIR:-/tmp}/chrombase-paired.XXXXXX")
trap 'rm -rf "$work"' EXIT
miniprot -t "${SLURM_CPUS_PER_TASK:-4}" -d "$work/genome.mpi" "$genome"
miniprot -t "${SLURM_CPUS_PER_TASK:-4}" "$work/genome.mpi" "$proteins" > "$work/hits.paf"
gzip -c "$work/hits.paf" > "$output/projection.paf.gz.tmp"
mv "$output/projection.paf.gz.tmp" "$output/projection.paf.gz"
sha256sum "$genome" "$proteins" "$annotated_hits" | awk '{n=split($2,a,"/"); print $1, a[n]}' > "$output/inputs.sha256"
cp "$annotated_hits" "$output/annotated.rbh"
miniprot --version > "$output/miniprot.version"
