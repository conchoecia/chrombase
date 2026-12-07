"""Write a decision and reason for each accession under a retained-coverage rule."""

import argparse
import csv


def decisions(rows, minimum):
    if not 0 <= minimum <= 1:
        raise ValueError("Minimum retained fraction must be between 0 and 1")
    for row in rows:
        reason = row["coverage_status"]
        if reason == "ok":
            reason = (
                "retained"
                if float(row["retained_fraction"]) >= minimum
                else "below minimum"
            )
        yield {
            "accession": row["accession"],
            "retained_fraction": row["retained_fraction"],
            "minimum": minimum,
            "included": reason == "retained",
            "reason": reason,
        }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("coverage", type=argparse.FileType("r"))
    p.add_argument("output", type=argparse.FileType("w"))
    p.add_argument("--minimum", type=float, required=True)
    args = p.parse_args()
    writer = csv.DictWriter(
        args.output,
        delimiter="\t",
        fieldnames=["accession", "retained_fraction", "minimum", "included", "reason"],
    )
    writer.writeheader()
    writer.writerows(
        decisions(csv.DictReader(args.coverage, delimiter="\t"), args.minimum)
    )
