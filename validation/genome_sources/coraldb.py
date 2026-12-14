"""Convert a saved CoralDB file index to TSV. Reads local JSON only."""

import csv
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote

SITE = "https://www.coraldb.net"
INDEX = SITE + "/downloadData/getGenomeDownloadTree"
PAGE = SITE + "/page/download/genomeDownload"
GENOME_ENDINGS = (".genomic.fa", "_genome_soft_v2.fa", "_genome_v2_soft.fa", ".fasta")


def download_url(item):
    path = item["path"]
    if (item["source"] != "coral" or not re.fullmatch(r"[\w.-]+/[\w.-]+", path)
            or ".." in path or path.split("/")[1] != item["name"]):
        raise ValueError("Unexpected CoralDB file record")
    return SITE + "/downloadData/downloadGenome?path=" + quote(path, safe="")


def records(tree):
    host, = [root for root in tree if root["name"] == "Coral Genome"]
    for family in host["children"]:
        for genus in family["children"]:
            for species in genus["children"]:
                name = species["name"].replace("_", " ")
                if name == "All species UCE":
                    continue
                if not re.fullmatch(r"[A-Z][a-z]+ [a-z]+", name):
                    raise ValueError(f"Review unexpected species label {name!r}")
                # Some species have separate V1 and V2 folders.
                children = species["children"]
                folders = [c for c in children if c.get("directory")]
                if folders and len(folders) != len(children):
                    raise ValueError(f"Mixed files and release folders for {name}")
                for folder in folders or [species]:
                    files = folder["children"]
                    genome, = [f for f in files if f["name"].endswith(GENOME_ENDINGS)]
                    annotations = [f for f in files if f["name"].endswith(".gff3")]
                    if len(annotations) > 1:
                        raise ValueError(f"Multiple annotations for {name}")
                    version = folder["name"] if folders else ""
                    yield {
                        "catalog_id": "CoralDB:" + genome["path"].split("/")[0],
                        "source": "CoralDB",
                        "organism_name": name,
                        "assembly_name": genome["name"],
                        "source_version": version,
                        "genome_file": genome["name"],
                        "genome_bytes": genome["size"],
                        "genome_url": download_url(genome),
                        "gff_url": download_url(annotations[0]) if annotations else "",
                        "access": "file listed, download access untested",
                        "metadata_url": INDEX,
                        "landing_url": PAGE,
                    }


def main(path):
    tree = json.loads(Path(path).read_text(encoding="utf-8"))
    rows = sorted(records(tree), key=lambda r: r["catalog_id"])
    if not rows or len({r["catalog_id"] for r in rows}) != len(rows):
        raise ValueError("Expected nonempty, distinct CoralDB records")
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("Usage: python3 coraldb.py INDEX.json")
    main(sys.argv[1])
