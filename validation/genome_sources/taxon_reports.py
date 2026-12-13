"""List public NCBI species queries and summarize local responses for unlinked rows.

The exact binomial is a search key. Sharing a name does not identify an assembly.
No network access. Generate archive_links.tsv first.
"""

import argparse
from collections import defaultdict
import csv
import json
from pathlib import Path
import re
import sys
from urllib.parse import quote

ROOT = Path(__file__).resolve().parent
BASE = "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/"
OPTIONS = "/dataset_report?filters.assembly_version=all_assemblies&page_size=200"


def table(path):
    with path.open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def queries(directory=ROOT):
    linked = {r["catalog_id"] for r in table(directory / "archive_links.tsv")
              if r["archive_status"] != "not returned"}
    names = defaultdict(list)
    for filename in ("portal_records.tsv", "assembly_files.tsv", "coraldb.tsv"):
        for row in table(directory / filename):
            name = row["organism_name"]
            if row["catalog_id"] not in linked and re.fullmatch("[A-Z][a-z]+ [a-z]+", name):
                names[name].append(row["source"])
    for name, sources in sorted(names.items()):
        yield name, sources, name.replace(" ", "_") + ".json", BASE + quote(name) + OPTIONS


def summarize(name, sources, url, payload):
    if (not isinstance(payload, dict) or "error" in payload or payload.get("next_page_token")
            or (payload and "reports" not in payload)):
        raise ValueError(f"Check error or incomplete response for {name}")
    reports = payload.get("reports", [])
    if payload and len(reports) != int(payload["total_count"]):
        raise ValueError(f"Incomplete response for {name}")
    accessions = set()
    exact = []
    others = set()
    for report in reports:
        acc = report["accession"]
        if acc in accessions or not re.fullmatch(r"GC[AF]_[0-9]{9}\.[0-9]+", acc):
            raise ValueError(f"Repeated or invalid accession for {name}")
        accessions.add(acc)
        info = report["assembly_info"]
        if info["assembly_status"] != "current":
            continue
        label = report["organism"]["organism_name"]
        if label != name:
            others.add(label)
            continue
        length = int(report["assembly_stats"]["total_sequence_length"])
        level = info["assembly_level"]
        if length <= 0 or level not in ("Chromosome", "Complete Genome", "Scaffold", "Contig"):
            raise ValueError(f"Check assembly metadata for {acc}")
        exact.append(f"{acc} ({level}, {length} bp)")
    return {
        "source": "NCBI Datasets", "queried_name": name, "survey_sources": " | ".join(sorted(set(sources))),
        "survey_rows": len(sources), "response": "reports" if reports else "empty response",
        "all_versions_returned": len(reports), "current_same_name": len(exact),
        "current_same_name_accessions": " | ".join(sorted(exact)),
        "other_current_names": " | ".join(sorted(others)), "entry_url": url,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--urls", action="store_true", help="Print response filenames and metadata URLs")
    parser.add_argument("directory", type=Path, nargs="?", help="Local directory of saved metadata JSON")
    args = parser.parse_args()
    if args.urls == bool(args.directory):
        parser.error("Supply either --urls or a response directory")
    rows = []
    for name, sources, filename, url in queries():
        if args.urls:
            print(filename, url, sep="\t")
        else:
            payload = json.loads((args.directory / filename).read_text(encoding="utf-8"))
            rows.append(summarize(name, sources, url, payload))
    if not args.urls:
        if not rows:
            parser.error("No eligible species names")
        writer = csv.DictWriter(sys.stdout, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
