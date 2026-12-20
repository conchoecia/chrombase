#!/usr/bin/env python3
"""Produce local sequence evidence without downloading data or changing the catalog."""

import argparse
from contextlib import nullcontext
import csv
import json
import lzma
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from external_genomes import contig_evidence as ev, assembly_inventory as inv, trace_blocks  # noqa: E402
from external_genomes import file_manifest, gap_evidence, registry_evidence  # noqa: E402
from external_genomes import component_layout, path_evidence, profile_scan  # noqa: E402
from external_genomes import inventory_scan  # noqa: E402


def parser():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    profile = sub.add_parser("profile", help="Read a local FASTA, or - for standard input")
    profile.add_argument("fasta")
    profile.add_argument("output", type=Path, help="New gzip TSV profile")
    profile.add_argument(
        "--min-gap", type=int, default=10, help="Minimum consecutive Ns separating blocks"
    )
    profile.add_argument("--window", type=int, default=4096, help="Bases per sample")
    profile.add_argument("--expected-bp", type=int, help="Verify total span before publishing")
    inventories = sub.add_parser(
        "scan-inventories", help="Screen all supplied report versions by record lengths"
    )
    inventories.add_argument("manifest", type=Path, help="TSV of id, kind, path and sha256")
    inventories.add_argument("--matches", dest="members", type=Path, required=True, help="New evidence TSV")
    scan = sub.add_parser("scan", help="Find candidate pairs in a list of completed profiles")
    scan.add_argument("manifest", type=Path, help="TSV of id, profile and sha256")
    scan.add_argument("--matches", dest="members", type=Path, required=True, help="New lead TSV")
    scan.add_argument("--min-non-n", type=int, default=50000, help="Minimum non-N bases per shared unit")
    pair = sub.add_parser("compare", help="Compare two completed profiles")
    pair.add_argument("left", type=Path)
    pair.add_argument("right", type=Path)
    pair.add_argument("--members", type=Path, help="Create a TSV with matched and unmatched intervals")
    layout = sub.add_parser("layout", help="Check complete scaffold placements using saved profiles")
    layout.add_argument("assembly", type=Path, help="Profile of the assembled records")
    layout.add_argument("components", type=Path, help="Profile of the input scaffolds")
    layout.add_argument("--members", type=Path, help="New TSV of verified component placements")
    paths = sub.add_parser("paths", help="Verify signed explicit-gap paths against a product profile")
    paths.add_argument("product", type=Path, help="Completed profile of the published product")
    paths.add_argument("layout", type=Path, help="Signed .assembly paths with explicit hic_gap entries")
    paths.add_argument("draft", help="Input FASTA or - for stdin")
    paths.add_argument("--members", type=Path, help="New TSV of paths and product records")
    gaps = sub.add_parser("gaps", help="Compare gap locations with NCBI coordinate metadata")
    gaps.add_argument("profile", type=Path)
    gaps.add_argument("accession")
    gaps.add_argument("report", type=Path)
    gaps.add_argument("gap_table", type=Path)
    gaps.add_argument("--scope", choices=inv.SCOPES, default="all")
    gaps.add_argument("--members", type=Path, help="Write record layout correspondences")
    archive = sub.add_parser(
        "archive", help="Compare a local profile with a versioned NCBI assembly report"
    )
    archive.add_argument("profile", type=Path)
    archive.add_argument("accession")
    archive.add_argument("report", type=Path, help="NCBI assembly_report.txt or its gzip copy")
    archive.add_argument("--ena", type=Path, help="ENA sequence metadata in TSV or TSV.gz")
    archive.add_argument("--members", type=Path, help="Create a TSV of archive sequence evidence")
    index = sub.add_parser("index", help="Compare a FASTA index with a versioned NCBI report")
    index.add_argument("fai", type=Path, help="Local five-column .fai or its gzip copy")
    index.add_argument("accession")
    index.add_argument("report", type=Path, help="NCBI assembly_report.txt or its gzip copy")
    index.add_argument("--scope", choices=inv.SCOPES, default="all")
    index.add_argument("--expected-records", type=int, help="Check source index completeness")
    index.add_argument("--expected-bp", type=int, help="Verify the source index span")
    index.add_argument("--members", type=Path, help="List both inventories and length copy counts")
    manifest = sub.add_parser("manifest", help="Compare a published file MD5 with an NCBI manifest")
    manifest.add_argument("accession")
    manifest.add_argument("report", type=Path, help="NCBI assembly report, plain or gzip")
    manifest.add_argument("manifest", type=Path, help="Text checksum file from the same archive folder")
    manifest.add_argument("md5", help="Depositor MD5 of the selected file")
    manifest.add_argument("--form", choices=file_manifest.FORMS, required=True)
    manifest.add_argument("--bytes", type=int, help="Reported size of the selected file")
    size = sub.add_parser("size", help="Test the reported byte count of an uncompressed FASTA")
    size.add_argument("accession")
    size.add_argument("report", type=Path, help="Versioned NCBI assembly report")
    size.add_argument("bytes", type=int, help="Exact reported file size in bytes")
    size.add_argument("--scope", choices=inv.SCOPES, default="all")
    size.add_argument("--header", choices=("name", "accession", "molecule"), default="name")
    size.add_argument("--width", type=int, default=60, help="Bases per line, or 0 for unwrapped")
    size.add_argument("--crlf", action="store_true", help="Use two-byte line endings")
    registry = sub.add_parser("refgenie", help="Compare a local FASTA with Refgenie v4 metadata")
    registry.add_argument("fasta", type=Path)
    registry.add_argument("accession")
    registry.add_argument("report", type=Path, help="Versioned NCBI assembly report")
    registry.add_argument("digest", help="Collection identifier from the genome lookup")
    registry.add_argument("metadata", type=Path, help="Local v4 sequences metadata JSON or JSON.gz")
    registry.add_argument("--members", type=Path, help="Create a TSV of record matches")
    trace = sub.add_parser("trace", help="Trace scaffold blocks to whole or split local draft records")
    trace.add_argument("draft", type=Path)
    trace.add_argument("scaffolds", type=Path)
    trace.add_argument("--min-gap", type=int, default=10)
    trace.add_argument("--min-segment", type=int, default=1000, help="Minimum bp for a substring search")
    trace.add_argument(
        "--search-bp", type=int, default=100_000_000_000, help="Budget across substring searches"
    )
    trace.add_argument("--members", type=Path, help="Create a TSV with draft intervals")
    diff = sub.add_parser("diff", help="Compare a selected pair of FASTA records by ordinal")
    for side in ("left", "right"):
        diff.add_argument(side, type=Path, help="Local FASTA")
        diff.add_argument(f"--{side}-record", type=int, required=True, help="One-based ordinal")
    diff.add_argument("--reverse", action="store_true", help="Compare the right reverse complement")
    diff.add_argument("--limit", type=int, default=30, help="Maximum mismatch intervals to print")
    return p


def run(args):
    if args.command == "manifest":
        return file_manifest.compare(
            args.accession, args.report, args.manifest, args.form, args.md5, args.bytes
        )
    if args.command == "size":
        _, entries = inv.assembly_report(args.report, args.accession)
        result = inv.fasta_size(
            entries, args.bytes, args.scope, args.header, args.width, args.crlf
        )
        return dict(accession=args.accession, **result)
    if args.command == "profile":
        with nullcontext(sys.stdin.buffer) if args.fasta == "-" else open(args.fasta, "rb") as inp:
            return ev.save_profile(inp, args.output, args.min_gap, args.window, args.expected_bp)
    if args.command == "diff":
        with args.left.open("rb") as left, args.right.open("rb") as right:
            return ev.differences(
                ev.select_record(left, args.left_record),
                ev.select_record(right, args.right_record),
                args.reverse,
                args.limit,
            )
    if args.command == "trace":

        def evaluate(handle):
            with args.draft.open("rb") as src, args.scaffolds.open("rb") as dst:
                return trace_blocks.trace(
                    src, dst, handle, args.min_gap, args.min_segment, args.search_bp
                )
    elif args.command == "layout":
        assembly = ev.read_profile(args.assembly)
        components = ev.read_profile(args.components)

        def evaluate(handle):
            return component_layout.place(assembly, components, handle)

    elif args.command == "paths":
        product = ev.read_profile(args.product)
        with args.layout.open("rb") as handle:
            layout = path_evidence.read_layout(ev.binary_input(handle))

        def evaluate(handle):
            with nullcontext(sys.stdin.buffer) if args.draft == "-" else open(args.draft, "rb") as src:
                return path_evidence.verify(product, layout, ev.binary_input(src), handle)

    elif args.command == "scan-inventories":

        def evaluate(handle):
            return inventory_scan.scan(args.manifest, handle)

    elif args.command == "scan":

        def evaluate(handle):
            return profile_scan.scan(args.manifest, handle, args.min_non_n)

    elif args.command == "refgenie":

        def evaluate(handle):
            with args.fasta.open("rb") as fasta:
                return registry_evidence.compare(
                    fasta, args.accession, args.report, args.metadata, args.digest, handle
                )
    elif args.command == "index":
        rows = inv.read_index(args.fai)
        if args.expected_records is not None and args.expected_records != len(rows):
            raise ValueError("Unexpected FASTA index record count")
        if args.expected_bp is not None and args.expected_bp != sum(row.bp for row in rows):
            raise ValueError("Unexpected FASTA index span")
        _, entries = inv.assembly_report(args.report, args.accession)

        def evaluate(handle):
            return dict(
                accession=args.accession, **inv.compare_index(rows, entries, args.scope, handle)
            )

    elif args.command == "gaps":
        profile = ev.read_profile(args.profile)
        _, entries = inv.assembly_report(args.report, args.accession)

        def evaluate(handle):
            summary = gap_evidence.compare(profile, entries, args.gap_table, args.scope, handle)
            return dict(accession=args.accession, **summary)

    elif args.command == "archive":
        profile = ev.read_profile(args.profile)
        gb, entries = inv.assembly_report(args.report, args.accession)
        checksums = inv.ena_checksums(args.ena, gb, entries) if args.ena else {}

        def evaluate(handle):
            return dict(
                accession=args.accession, **inv.compare_inventory(profile, entries, checksums, handle)
            )
    else:
        left, right = ev.read_profile(args.left), ev.read_profile(args.right)

        def evaluate(handle):
            return ev.compare(left, right, handle)

    if args.members is None:
        return evaluate(None)
    with NamedTemporaryFile(mode="w", encoding="utf-8", newline="", dir=args.members.parent) as out:
        result = evaluate(out)
        out.flush()
        os.link(out.name, args.members)
        return result


def main():
    p = parser()
    try:
        result = run(p.parse_args())
    except (OSError, ValueError, EOFError, csv.Error, lzma.LZMAError, OverflowError) as exc:
        p.error(str(exc))
    print(json.dumps(result, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
