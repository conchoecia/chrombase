"""Reproduce the inventory examples from a sequence-report JSONL and intake TSV."""

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "src"))
from chromosome_inventory import inventory


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("intake", type=argparse.FileType("r"))
    p.add_argument("sequence_report", type=argparse.FileType("r"))
    p.add_argument("outdir", type=Path)
    args = p.parse_args()
    rows = defaultdict(list)
    for line in args.sequence_report:
        if line.strip():
            rec = json.loads(line)
            rows[rec["assembly_accession"]].append(rec)
    spans = {
        rec["Assembly Accession"]: int(rec["Assembly Stats Total Sequence Length"])
        for rec in csv.DictReader(args.intake, delimiter="\t")
        if rec["Assembly Accession"] in rows
    }
    args.outdir.mkdir(parents=True, exist_ok=True)
    summaries, categories, parts = [], [], []
    for acc, records in sorted(rows.items()):
        summary, groups, molecules = inventory(acc, records, spans[acc])
        summaries.append(summary)
        categories.extend(groups)
        parts.extend(molecules)
    for name, data in (
        ("coverage", summaries),
        ("by_role", categories),
        ("records", parts),
    ):
        with (args.outdir / (name + ".tsv")).open("w") as out:
            writer = csv.DictWriter(
                out, fieldnames=data[0], delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    main()
