import sys
from pathlib import Path

sys.path.insert(0, str(Path(snakemake.scriptdir).parent / "src"))
import GenDB

GenDB.publish_download(Path(snakemake.input.stage), list(map(Path, snakemake.output)))
