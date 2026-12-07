import sys
from pathlib import Path

sys.path.insert(0, str(Path(snakemake.scriptdir).parent / "src"))
import GenDB

GenDB.download_unzip_genome(snakemake.wildcards.assemAnn, snakemake.output.stage,
                            snakemake.params.datasets, threads=snakemake.threads)
