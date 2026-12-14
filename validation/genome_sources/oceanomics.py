"""Rebuild the OceanOmics inventory from public listings and small text reports only.

The default is offline. --collect creates a new metadata snapshot in a new
directory. The only requests permitted are a bucket listing under species/
and a listed, size-limited .gfastats.txt report for the same dated assembly.
"""

import argparse
from collections import defaultdict
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys
from time import sleep
from urllib.parse import urlencode
from urllib.request import build_opener, HTTPRedirectHandler, Request
from xml.etree import ElementTree

ROOT = "https://minderoo-oceanomics.s3.amazonaws.com/"
REGISTRY = "https://registry.opendata.aws/oceanomics/"
PREFIX = "species/"
NS = "{http://s3.amazonaws.com/doc/2006-03-01/}"
STEM = re.compile(
    r"species/(?P<species>[A-Z][a-z]+_[a-z]+)/(?P<sample>[A-Za-z0-9]+)/assembly_curated/"
    r"(?P<name>(?P=sample)\.(?P<hap>hap[12])\.cur\.(?P<stamp>[0-9]{8}))"
)
FIELDS = ("Total scaffold length", "# scaffolds", "Scaffold N50",
          "Total contig length", "Total gap length in scaffolds")


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


def listing_url(prefix=PREFIX, token=""):
    params = {"list-type": 2, "prefix": prefix}
    if token:
        params["continuation-token"] = token
    return ROOT + "?" + urlencode(params)


def read_public(url, limit):
    sleep(2.2)
    request = Request(url, headers={"User-Agent": "Chrombase metadata survey"})
    with build_opener(NoRedirect).open(request, timeout=40) as response:
        data = response.read(limit + 1)
    if len(data) > limit:
        raise ValueError("Oversize metadata response")
    return data


def inventory(load=read_public):
    """Read every page. Keep exact public assembly keys and byte counts only."""
    token = ""
    seen = set()
    sizes = {}
    while True:
        data = load(listing_url(token=token), 4_000_000)
        if b"<!DOCTYPE" in data.upper():
            raise ValueError("Unexpected XML declaration")
        doc = ElementTree.fromstring(data)
        if doc.tag != NS + "ListBucketResult" or doc.findtext(NS + "Prefix") != PREFIX:
            raise ValueError("Unexpected bucket response")
        for item in doc.findall(NS + "Contents"):
            key = item.findtext(NS + "Key")
            if not key:
                raise ValueError("Missing key in bucket listing")
            if "/assembly_curated/" not in key:
                continue
            suffix = re.search(r"\.(?:fasta(?:\.gz)?|gfastats\.txt)$", key)
            if not suffix:
                if re.search(r"\.(?:fa|fna)(?:\.gz)?$", key):
                    raise ValueError("Review a new sequence naming scheme")
                continue
            if not STEM.fullmatch(key[:suffix.start()]) or key in sizes:
                raise ValueError("Unexpected or repeated curated assembly key")
            sizes[key] = int(item.findtext(NS + "Size"))
        truncated = doc.findtext(NS + "IsTruncated")
        if truncated == "false":
            return sizes
        token = doc.findtext(NS + "NextContinuationToken")
        if truncated != "true" or not token or token in seen:
            raise ValueError("Incomplete or circular bucket listing")
        seen.add(token)


def read_metrics(data):
    text = data.decode("utf-8")
    values = {}
    for label in FIELDS:
        hits = re.findall(r"^\s*" + re.escape(label) + r"[ \t:]+([\d,]+)\s*$",
                          text, re.MULTILINE)
        # Some reports repeat Scaffold N50 in a second summary block.
        unique = {int(hit.replace(",", "")) for hit in hits}
        if len(unique) != 1:
            raise ValueError("Missing or conflicting gfastats field " + label)
        values[label] = unique.pop()
    return values


def groups(sizes):
    by_stem = defaultdict(dict)
    for key, size in sorted(sizes.items()):
        match = re.fullmatch(r"(.+)\.fasta(\.gz)?", key)
        if not match:
            continue
        stem = match[1]
        if not STEM.fullmatch(stem) or type(size) is not int or size < 0:
            raise ValueError("Invalid FASTA metadata")
        if size:
            by_stem[stem][match[2] or "plain"] = key
        else:
            print("Excluded empty object", key, file=sys.stderr)
    if not by_stem:
        raise ValueError("No nonempty curated assemblies found")
    return by_stem


def collect(directory):
    directory.mkdir()
    sizes = inventory()
    snapshot = {"sizes": sizes, "reports": {},
                "reviewed_on": datetime.now(timezone.utc).date().isoformat()}
    for stem in groups(sizes):
        key = stem + ".gfastats.txt"
        if key in sizes:
            size = sizes[key]
            if not 0 < size <= 30_000:
                raise ValueError("Unexpected report size")
            data = read_public(ROOT + key, size)
            if len(data) != size:
                raise ValueError("Report length differs from listing")
            snapshot["reports"][key] = read_metrics(data)
    (directory / "inventory.json").write_text(json.dumps(snapshot, sort_keys=True), encoding="utf-8")


def records(snapshot):
    sizes = snapshot["sizes"]
    for stem, versions in sorted(groups(sizes).items()):
        info = STEM.fullmatch(stem)
        key = versions.get(".gz") or versions["plain"]
        other = versions["plain"] if len(versions) == 2 else ""
        report = stem + ".gfastats.txt"
        metrics = {}
        if report in sizes:
            metrics = snapshot["reports"][report]
            if any(type(metrics[k]) is not int or metrics[k] < 0 for k in FIELDS):
                raise ValueError("Invalid gfastats values")
            total, count, n50, contigs, gaps = (metrics[k] for k in FIELDS)
            if total != contigs + gaps or not (0 < n50 <= total and 0 < count <= total):
                raise ValueError("Inconsistent scaffold metrics")
        yield {
            "catalog_id": "OceanOmics:" + info["name"],
            "source": "OceanOmics", "organism_name": info["species"].replace("_", " "),
            "assembly_name": info["name"], "specimen": info["sample"],
            "haplotype": info["hap"], "file_stamp": info["stamp"],
            "total_length": metrics.get("Total scaffold length", ""),
            "scaffolds": metrics.get("# scaffolds", ""), "scaffold_n50": metrics.get("Scaffold N50", ""),
            "genome_file": key.rsplit("/", 1)[1], "genome_bytes": sizes[key],
            "genome_url": ROOT + key, "alternate_url": ROOT + other if other else "",
            "alternate_bytes": sizes.get(other, ""),
            "stats_url": ROOT + report if metrics else "",
            "metadata_url": listing_url(stem.rsplit("/", 1)[0] + "/"),
            "landing_url": REGISTRY, "access": "file listed, download untested",
            "reviewed_on": snapshot["reviewed_on"],
        }


def add_project_links(rows, pages):
    """Keep public archive leads separate from provider-declared accessions and levels."""
    by_species = defaultdict(list)
    accessions = set()
    for page in pages:
        for record in page["reports"]:
            acc = record["accession"]
            info = record["assembly_info"]
            project_ids = {project["accession"] for group in info.get("bioproject_lineage", [])
                           for project in group["bioprojects"]}
            if "PRJNA1046164" not in project_ids:
                raise ValueError("Unexpected project lineage")
            if acc in accessions or not re.fullmatch(r"GC[AF]_[0-9]+\.[0-9]+", acc):
                raise ValueError("Repeated or malformed archive accession")
            accessions.add(acc)
            level = info["assembly_level"]
            if level not in ("Complete Genome", "Chromosome", "Scaffold", "Contig"):
                raise ValueError("Unexpected archive level")
            length = int(record["assembly_stats"]["total_sequence_length"])
            if length <= 0:
                raise ValueError("Invalid archive length")
            by_species[record["organism"]["organism_name"]].append(
                (acc, info["assembly_name"], length, level))
    if not pages or pages[-1].get("next_page_token") or len(accessions) != int(pages[0]["total_count"]):
        raise ValueError("Supply all pages of the public BioProject report")

    for row in rows:
        names, lengths, conflicts, details = [], [], [], []
        for acc, name, length, level in sorted(by_species[row["organism_name"]]):
            if name == row["assembly_name"]:
                names.append(acc)
                if row["total_length"] and length != row["total_length"]:
                    conflicts.append(acc)
            if length == row["total_length"]:
                lengths.append(acc)
            if acc in names or acc in lengths:
                details.append(f"{acc} ({level}, {length} bp)")
        row.update(same_name_accessions=";".join(names),
                   same_length_accessions=";".join(lengths),
                   name_length_conflicts=";".join(conflicts),
                   archive_details="; ".join(details))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="Local metadata snapshot directory")
    parser.add_argument("--collect", action="store_true", help="Fetch public listings and statistics")
    parser.add_argument("--project-report", type=Path, nargs="+",
                        help="Optional local pages of the NCBI PRJNA1046164 JSON report in order")
    args = parser.parse_args()
    if args.collect:
        collect(args.directory)
    snapshot = json.loads((args.directory / "inventory.json").read_text(encoding="utf-8"))
    rows = list(records(snapshot))
    if len(rows) != len({r["catalog_id"] for r in rows}):
        raise ValueError("Repeated assembly ID")
    if args.project_report:
        add_project_links(rows, [json.loads(p.read_text(encoding="utf-8")) for p in args.project_report])
    fields = [key for key in rows[0] if key != "reviewed_on"] + ["reviewed_on"]
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)


if __name__ == "__main__":
    main()
