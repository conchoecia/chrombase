"""Translate a half-open interval with the accession-specific membership map and a documented AGP."""

import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from chromosome_coordinates import placements, to_chromosome, to_records

if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("map", type=argparse.FileType("r"))
    p.add_argument("agp", type=argparse.FileType("r"))
    for arg in ("accession", "unit", "chromosome", "object"):
        p.add_argument("--" + arg, required=True)
    p.add_argument(
        "--record",
        help="Convert from this record to the object. Otherwise convert from the object.",
    )
    p.add_argument("start", type=int)
    p.add_argument("end", type=int)
    args = p.parse_args()
    parts = [
        r
        for r in csv.DictReader(args.map, delimiter="\t")
        if (r["accession"], r["assembly_unit"], r["chromosome"])
        == (args.accession, args.unit, args.chromosome)
    ]
    layout = placements(parts, args.agp, args.object)
    out = csv.writer(sys.stdout, delimiter="\t")
    out.writerow(["sequence", "start0", "end0", "orientation"])
    if args.record:
        c = layout[layout.aliases[args.record]]
        out.writerow(
            [args.object, *to_chromosome(c, args.start, args.end), c.orientation]
        )
    else:
        for record, start, end, orientation in to_records(layout, args.start, args.end):
            out.writerow([record or "(gap)", start, end, orientation or "."])
