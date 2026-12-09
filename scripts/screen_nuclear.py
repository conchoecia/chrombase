"""Fetch sequence metadata in bounded batches and screen both eligible NCBI levels."""
import argparse
from contextlib import ExitStack
import csv
import json
import re
from pathlib import Path
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nuclear import LEVELS
from chromosome_inventory import inventory


def query(datasets, arguments, destination):
    # A historical accession can disappear. The CLI returns status 1 for an
    # empty filtered result as well as for transport errors; keep them distinct.
    command = [datasets, "summary", "genome", "accession", *arguments,
               "--report", "sequence", "--as-json-lines"]
    transient = r"timeout|timed out|deadline exceeded|connection (?:reset|refused)|temporar|too many requests|\b(?:429|5\d\d)\b"
    for attempt in range(3):
        # Opening again discards a partial response from the preceding attempt.
        with destination.open("w") as out:
            result = subprocess.run(command, stdout=out, stderr=subprocess.PIPE, text=True)
        if result.returncode == 0:
            return
        if "Error: No accessions match current filters" in result.stderr.splitlines():
            destination.write_text("")
            return
        if attempt == 2 or not re.search(transient, result.stderr, flags=re.I):
            raise RuntimeError(f"NCBI sequence report request failed: {result.stderr.strip()}")
        time.sleep(5 * (2 ** attempt))


def screen(intake, output, datasets, coverage, groups, chromosome_map):
    spans = {}
    with open(intake) as table:
        for row in csv.DictReader(table, delimiter="\t"):
            if row["Assembly Level"] not in LEVELS:
                continue
            acc = row["Assembly Accession"]
            value = row["Assembly Stats Total Sequence Length"].strip()
            span = int(value) if value and value.lower() not in {"na", "nan"} else None
            if acc in spans and span != spans[acc]:
                raise ValueError(f"Conflicting assembly spans for {acc}")
            spans[acc] = span
    wanted = sorted(spans)
    with tempfile.TemporaryDirectory(dir=Path(output).parent) as tmp:
        paths = [Path(output), Path(coverage), Path(groups), Path(chromosome_map)]
        staged = [Path(tmp, str(n)) for n in range(len(paths))]
        with ExitStack() as stack:
            streams = [stack.enter_context(p.open("w")) for p in staged]
            fields = [
                ["Assembly Accession", "nuclear_screen"],
                ["accession", "retained_bp", "excluded_bp", "sequence_report_bp", "denominator",
                 "denominator_bp", "retained_fraction", "coverage_status", "retained_fasta_records",
                 "assembly_supported_chromosomes"],
                ["accession", "assembly_unit", "role", "disposition", "bases"],
                ["accession", "assembly_unit", "record", "chromosome", "deposited_name", "length_bp",
                 "membership_source", "genbank_accession", "refseq_accession", "coordinate_status"],
            ]
            writers = [csv.DictWriter(stream, fieldnames=cols, delimiter="\t") for stream, cols in zip(streams, fields)]
            for writer in writers:
                writer.writeheader()
            for offset in range(0, len(wanted), 30):
                batch = wanted[offset:offset+30]
                ids, report = Path(tmp, "ids"), Path(tmp, "sequences.jsonl")
                ids.write_text("\n".join(batch) + "\n")
                query(datasets, ["--inputfile", str(ids)], report)
                # Do not materialize every scaffold in a multi-assembly batch.
                # NCBI may interleave accessions, so spool one JSONL per assembly.
                members = {acc: Path(tmp, f"member-{i}.jsonl") for i, acc in enumerate(batch)}
                with ExitStack() as files, report.open() as stream:
                    destinations = {acc: files.enter_context(path.open("w")) for acc, path in members.items()}
                    requested_roots = {acc.rsplit(".", 1)[0] for acc in members}
                    for line in stream:
                        if not line.strip():
                            continue
                        accession = json.loads(line)["assembly_accession"]
                        if accession not in members:
                            if accession.rsplit(".", 1)[0] in requested_roots:
                                continue  # A newer revision cannot satisfy the requested one.
                            raise ValueError(f"Unexpected accession {accession} in NCBI batch response")
                        destinations[accession].write(line)
                for acc, path in members.items():
                    # Some withdrawn versions are absent even from a successful
                    # response. Retry them alone before recording this explicitly.
                    if path.stat().st_size == 0:
                        # --assembly-version all can return every version even
                        # when given an accession.version. Select the exact one.
                        query(datasets, [acc, "--assembly-version", "all"], report)
                        with report.open() as src, path.open("w") as dst:
                            for line in src:
                                if not line.strip():
                                    continue
                                found = json.loads(line)["assembly_accession"]
                                if found.rsplit(".", 1)[0] != acc.rsplit(".", 1)[0]:
                                    raise ValueError(f"Unexpected accession {found} for {acc}")
                                if found == acc:
                                    dst.write(line)
                    if path.stat().st_size == 0:
                        writers[0].writerow({"Assembly Accession": acc, "nuclear_screen": "sequence report unavailable"})
                        writers[1].writerow(dict(accession=acc, denominator="NCBI Assembly Stats Total Sequence Length",
                                                 denominator_bp=spans[acc], coverage_status="sequence report unavailable"))
                        continue
                    with path.open() as source:
                        rows = (json.loads(line) for line in source if line.strip())
                        try:
                            summary, categories, records = inventory(acc, rows, spans[acc])
                        except ValueError as exc:
                            # One malformed report excludes its assembly, not the whole taxon.
                            writers[0].writerow({"Assembly Accession": acc, "nuclear_screen": f"invalid sequence report: {exc}"})
                            writers[1].writerow(dict(accession=acc, denominator="NCBI Assembly Stats Total Sequence Length",
                                                     denominator_bp=spans[acc], coverage_status="invalid sequence report"))
                            continue
                    if not categories:
                        raise ValueError(f"Malformed empty sequence report for {acc}")
                    reasons = {row["disposition"] for row in categories}
                    status = "nuclear" if records else ", ".join(sorted(reasons))
                    writers[0].writerow({"Assembly Accession": acc, "nuclear_screen": status})
                    writers[1].writerow(summary)
                    writers[2].writerows(categories)
                    writers[3].writerows(records)
        for stage, dest in zip(staged, paths):
            stage.replace(dest)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("intake")
    parser.add_argument("output")
    for name in ("coverage", "groups", "chromosome_map"):
        parser.add_argument(name)
    parser.add_argument("--datasets", default="datasets")
    args = parser.parse_args()
    screen(**vars(args))
