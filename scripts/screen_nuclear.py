"""Fetch sequence metadata in bounded batches, screen both eligible NCBI levels, and cache the results."""
import argparse
from contextlib import ExitStack
import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from nuclear import LEVELS
from chromosome_inventory import inventory, with_denominator


def query(datasets, arguments, destination):
    # A historical accession can disappear. The CLI returns status 1 for an
    # empty filtered result as well as for transport errors; keep them distinct.
    command = [datasets, "summary", "genome", "accession", *arguments,
               "--report", "sequence", "--as-json-lines"]
    # The CLI reports a gateway that stopped answering as "[gateway] ... giving
    # up after 11 attempt(s)" with no status code; one ended a Metazoa screen.
    transient = (r"timeout|timed out|deadline exceeded|connection (?:reset|refused)|temporar|too many requests"
                 r"|\[gateway\]|\b(?:429|5\d\d)\b")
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


RULES = [Path(__file__).resolve().parents[1] / "src" / name for name in ("nuclear.py", "chromosome_inventory.py")]


def rule_fingerprint():
    """Identify the selection rule, so a changed rule never reuses old answers."""
    digest = hashlib.sha256()
    for path in RULES:
        digest.update(path.read_bytes())
    return digest.hexdigest()[:16]


def cached_result(cache, accession):
    """Where the screen result of one accession.version is kept."""
    prefix, number = accession.split("_", 1)
    return Path(cache, prefix, number[:3], f"{accession}.json.gz")


def store(result, destination):
    """Write one result into the cache. The rename keeps partial files out."""
    destination.parent.mkdir(parents=True, exist_ok=True)
    staged = destination.with_name(f".{destination.name}.{os.getpid()}.tmp")
    with gzip.open(staged, "wt") as out:
        json.dump(result, out)
    staged.replace(destination)


def evaluate(acc, path, span):
    """Screen one assembly's sequence report. A malformed report gives an error, not an exception."""
    with path.open() as source:
        rows = (json.loads(line) for line in source if line.strip())
        try:
            summary, categories, records = inventory(acc, rows, span)
        except ValueError as exc:
            # One malformed report excludes its assembly, not the whole taxon.
            return {"error": str(exc)}
    if not categories:
        raise ValueError(f"Malformed empty sequence report for {acc}")
    return {"summary": summary, "groups": categories, "records": records}


def fetch_alone(datasets, acc, report, path):
    """Ask for one assembly's report and keep only its exact version."""
    # --assembly-version all can return every version even when given an
    # accession.version, and it also finds withdrawn versions.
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


def fetch_missing(datasets, spans, cache, tmp):
    """Fetch and screen the assemblies the cache lacks, 30 per request.

    An accession.version names a fixed assembly, so its result is kept and
    reused by later screens that use the same selection rule. Only the
    result is kept, not NCBI's report: the kept records, the bases in each
    disposition, or the reason the report was invalid when the assembly's
    own request gives the same error. A report that cannot be found is not
    cached, so the next screen asks again.
    """
    wanted = sorted(spans)
    missing = [acc for acc in wanted if not cached_result(cache, acc).exists()]
    print(f"{len(wanted) - len(missing)} of {len(wanted)} screen results already cached in {cache}; "
          f"fetching {len(missing)}", file=sys.stderr)
    for offset in range(0, len(missing), 30):
        batch = missing[offset:offset+30]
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
                fetch_alone(datasets, acc, report, path)
            result = evaluate(acc, path, spans[acc]) if path.stat().st_size else None
            if result and "error" in result:
                # A large multi-assembly response can repeat an assembly's
                # records (GCA_021288785.3 and GCA_028645565.1 came back with
                # a repeated chromosome record). Believe an invalid report only
                # when the assembly's own request gives it too.
                fetch_alone(datasets, acc, report, path)
                result = evaluate(acc, path, spans[acc]) if path.stat().st_size else None
            if result:
                store(result, cached_result(cache, acc))
            path.unlink()


def screen(intake, output, datasets, coverage, groups, chromosome_map, cache=None):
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
        # Results are filed under the rule that produced them. Without a cache
        # directory, they live only for this screen.
        cache = Path(cache if cache else Path(tmp, "results"), rule_fingerprint())
        fetch_missing(datasets, spans, cache, tmp)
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
            for acc in wanted:
                path = cached_result(cache, acc)
                result = None
                if path.exists():
                    with gzip.open(path, "rt") as cached:
                        result = json.load(cached)
                if result is None or "error" in result:
                    status = ("sequence report unavailable" if result is None
                              else f"invalid sequence report: {result['error']}")
                    writers[0].writerow({"Assembly Accession": acc, "nuclear_screen": status})
                    writers[1].writerow(dict(accession=acc, denominator="NCBI Assembly Stats Total Sequence Length",
                                             denominator_bp=spans[acc], coverage_status=status.split(":")[0]))
                    continue
                records = result["records"]
                reasons = {row["disposition"] for row in result["groups"]}
                writers[0].writerow({"Assembly Accession": acc,
                                     "nuclear_screen": "nuclear" if records else ", ".join(sorted(reasons))})
                writers[1].writerow(with_denominator(result["summary"], spans[acc]))
                writers[2].writerows(result["groups"])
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
    parser.add_argument("--cache", help="directory of screen results, reused across screens with the same selection rule")
    args = parser.parse_args()
    screen(**vars(args))
