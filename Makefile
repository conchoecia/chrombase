PYTHON ?= python3

.PHONY: all fasta ncbi-tools genbargo update-genbargo ncbigff2chrom clean

all: fasta ncbi-tools genbargo

genbargo:
	$(PYTHON) scripts/install_genbargo.py

update-genbargo:
	$(PYTHON) scripts/install_genbargo.py --update

fasta:
	$(PYTHON) scripts/install_ncbi_cli.py fastapy

ncbi-tools:
	$(PYTHON) scripts/install_ncbi_cli.py

# This converter ships with Chrombase. Restore the tracked version only if missing.
ncbigff2chrom: scripts/NCBIgff2chrom.py

scripts/NCBIgff2chrom.py:
	git restore --source=HEAD --worktree -- "$@"

clean:
	rm -f dependencies/fasta.py bin/datasets bin/dataformat bin/datasets.exe bin/dataformat.exe
