import sys
from pathlib import Path

sys.path.insert(0, str(Path(snakemake.scriptdir).parent / "src"))
import GenDB

accession = snakemake.wildcards.assemAnn
stage = Path(snakemake.output.stage)
GenDB.download_annotations(accession, snakemake.params.datasets,
                           stage / (accession + ".pep"), stage / (accession + ".gff"))
