"""Search all supplied assembly versions by record-length inventory, offline."""

from array import array
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import re
import sys

from . import assembly_inventory as inv, contig_evidence as ev
from .profile_scan import _file_hash


SCOPES = ("all", "nuclear", "primary", "placed")
FIELDS = (
    "source_id source_kind source_sha256 source_records source_bp lengths_sha256 "
    "accession report_sha256 matching_scopes reports_checked check_performed outcome"
).split()
METHOD = (
    "Compared SHA-256 of all sorted record lengths with copy counts against each "
    "nonempty full, nuclear, primary and placed inventory. Sequence identity untested."
)


def _inputs(manifest):
    seen = set()
    with manifest.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t", strict=True)
        if next(rows, None) != ["id", "kind", "path", "sha256"]:
            raise ValueError("Expected id, kind, path and sha256 columns")
        for row in rows:
            if len(row) != 4 or any(not cell.strip() or re.search(r"[\x00-\x1f]", cell) for cell in row):
                raise ValueError(f"Invalid inventory list row {rows.line_num}")
            label, kind, filename, expected = row
            if label in seen or label != label.strip():
                raise ValueError(f"Expected a distinct ID on row {rows.line_num}")
            seen.add(label)
            if kind not in ("index", "profile", "report"):
                raise ValueError(f"Expected index, profile or report on row {rows.line_num}")
            if not re.fullmatch("[a-f0-9]{64}", expected):
                raise ValueError(f"Invalid SHA-256 on row {rows.line_num}")
            yield label, kind, manifest.parent / filename, expected


def _signature(entries):
    # Fixed-width lengths preserve the multiplicity of repeated values. Two
    # versions with equal totals and record counts can have different widths.
    lengths = array("Q", sorted(r.bp for r in entries))
    total = sum(lengths)
    if sys.byteorder != "little":
        lengths.byteswap()
    return len(lengths), total, sha256(lengths).hexdigest()


def _measure(label, kind, path, expected):
    if _file_hash(path) != expected:
        raise ValueError(f"Checksum differs for {label}")
    if kind == "report":
        _, entries = inv.assembly_report(path, label)
        values = {}
        for scope in SCOPES:
            rows = inv._select_scope(entries, scope)
            if rows:
                values[scope] = _signature(rows)
    elif kind == "index":
        values = {"source": _signature(inv.read_index(path))}
    else:
        values = {"source": _signature(ev.read_profile(path).records)}
    if _file_hash(path) != expected:
        raise ValueError(f"Inventory input changed for {label}")
    return values


def scan(manifest, target):
    """Write every matching version and an explicit negative for unmatched sources."""
    manifest = Path(manifest)
    digest = _file_hash(manifest)
    sources = []
    by_inventory = defaultdict(list)
    reports = scopes = 0
    for label, kind, path, expected in _inputs(manifest):
        values = _measure(label, kind, path, expected)
        if kind != "report":
            sources.append((label, kind, expected, values["source"]))
            continue
        reports += 1
        scopes += len(values)
        grouped = defaultdict(list)
        for scope, key in values.items():
            grouped[key].append(scope)
        for key, names in grouped.items():
            by_inventory[key].append((label, expected, ";".join(names)))
    if not reports or not sources:
        raise ValueError("Supply at least one report and one source index or profile")
    if _file_hash(manifest) != digest:
        raise ValueError("Inventory list changed while reading")
    writer = csv.writer(target, delimiter="\t", lineterminator="\n")
    writer.writerow(FIELDS)
    pairs = unmatched = 0
    for label, kind, checksum, key in sorted(sources):
        matches = by_inventory.get(key, ())
        pairs += len(matches)
        unmatched += int(not matches)
        for accession, report_hash, names in sorted(matches) or [("", "", "")]:
            writer.writerow((
                label, kind, checksum, *key, accession, report_hash, names, reports, METHOD,
                "equal_length_inventory" if matches else "no_equal_length_inventory",
            ))
    return dict(
        manifest_sha256=digest,
        sources=len(sources),
        reports=reports,
        nonempty_scopes=scopes,
        pairs_screened=len(sources) * reports,
        matching_pairs=pairs,
        unmatched_sources=unmatched,
        check_performed=METHOD,
    )
