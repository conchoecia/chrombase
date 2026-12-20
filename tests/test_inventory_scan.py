"""All inputs here are synthetic, including accession labels."""

import csv
import gzip
from hashlib import sha256
from io import BufferedReader, BytesIO, StringIO
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import assembly_inventory as inv, contig_evidence as ev, inventory_scan  # noqa: E402


def index(root, name, lengths):
    path = root / f"{name}.fai"
    text = "".join(f"p{i}\t{n}\t{100*i}\t{n}\t{n+1}\n" for i, n in enumerate(lengths, 1))
    path.write_text(text)
    return name, "index", path


def report(root, version, lengths, extra=None):
    label = f"GCA_000000011.{version}"
    path = root / f"archive-{version}.gz"
    lines = [f"# GenBank assembly accession: {label}", "# " + "\t".join(inv.COLUMNS)]
    for i, bp in enumerate(lengths, 1):
        lines.append(
            f"a{i}\tassembled-molecule\t{i}\tChromosome\tCM{i:06d}.{version}"
            f"\t<>\tna\tPrimary Assembly\t{bp}"
        )
    if extra:
        role, location, unit = extra
        lines.append(f"extra\t{role}\tna\t{location}\tXX000001.1\t<>\tna\t{unit}\t16")
    path.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
    return label, "report", path


def manifest(root, rows):
    path = root / "inputs.tsv"
    with path.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["id", "kind", "path", "sha256"])
        for label, kind, item in rows:
            writer.writerow([label, kind, item.name, sha256(item.read_bytes()).hexdigest()])
    return path


def run(rows, root):
    output = StringIO()
    result = inventory_scan.scan(manifest(root, rows), output)
    return result, list(csv.DictReader(StringIO(output.getvalue()), delimiter="\t"))


def test_extra_record_does_not_hide_a_later_exact_version(tmp_path):
    earlier = report(tmp_path, 1, [9, 7], ("unplaced-scaffold", "na", "Primary Assembly"))
    current = report(tmp_path, 2, [7, 9])
    mitochondrial = report(tmp_path, 3, [9, 7], ("assembled-molecule", "Mitochondrion", "non-nuclear"))
    source = index(tmp_path, "source", [9, 7])
    inputs = [source, current, mitochondrial, earlier]
    summary, rows = run(inputs, tmp_path)
    assert summary["pairs_screened"] == summary["matching_pairs"] == 3
    assert [r["matching_scopes"] for r in rows] == [
        "placed", "all;nuclear;primary;placed", "nuclear;primary;placed"
    ]
    assert [r["accession"] for r in rows] == [earlier[0], current[0], mitochondrial[0]]
    assert all(r["source_records"] == "2" and r["source_bp"] == "16" for r in rows)
    assert all(r["outcome"] == "equal_length_inventory" for r in rows)
    assert all("Sequence identity untested" in r["check_performed"] for r in rows)
    assert rows == run(reversed(inputs), tmp_path)[1]


def test_same_lengths_and_span_with_different_multiplicities(tmp_path):
    # Both have six entries, span 30 and the same set of distinct lengths.
    missing = index(tmp_path, "missing", [3, 5, 5, 5, 5, 7])
    same = index(tmp_path, "same", [5, 3, 7, 5, 3, 7])
    version = report(tmp_path, 1, [3, 3, 5, 5, 7, 7])
    summary, (a, b) = run([missing, same, version], tmp_path)
    assert summary["unmatched_sources"] == 1
    assert a["outcome"] == "no_equal_length_inventory" and not a["accession"]
    assert b["outcome"] == "equal_length_inventory"
    assert a["lengths_sha256"] != b["lengths_sha256"]
    assert a["source_bp"] == b["source_bp"] == "30"


def test_profiles_and_indexes_share_the_same_signature(tmp_path):
    path = tmp_path / "test.tsv.gz"
    ev.save_profile(BufferedReader(BytesIO(b">a\nATGC\n>b\nGCT\n")), path)
    rows = [
        ("measured", "profile", path),
        report(tmp_path, 1, [3, 4]),
        index(tmp_path, "listed", [3, 4]),
    ]
    summary, (a, b) = run(rows, tmp_path)
    assert summary["sources"] == 2
    assert a["lengths_sha256"] == b["lengths_sha256"]
    assert a["source_sha256"] != b["source_sha256"]
    assert b["source_kind"] == "profile"


def test_invalid_list_or_wrong_version(tmp_path):
    source = index(tmp_path, "source", [7])
    target = report(tmp_path, 1, [7])
    for bad in ([source], [target], [source, source, target], [source, ("x", "misc", target[2])],
                [source, ("GCA_000000011.9", "report", target[2])]):
        with pytest.raises(ValueError):
            run(bad, tmp_path)
    with pytest.raises(ValueError, match="columns"):
        inventory_scan.scan(source[2], StringIO())


def test_cli_atomic_output_and_input_binding(tmp_path):
    target = report(tmp_path, 1, [9])
    source = index(tmp_path, "local", [9])
    inputs = manifest(tmp_path, [target, source])
    output = tmp_path / "matches.tsv"
    cmd = [
        sys.executable, str(ROOT / "scripts/compare_assembly_contigs.py"), "scan-inventories",
        str(inputs), "--matches", str(output),
    ]
    before = source[2].read_bytes()
    source[2].write_bytes(before + b"\n")
    failed = subprocess.run(cmd, capture_output=True)
    assert failed.returncode and b"Checksum differs" in failed.stderr
    assert not output.exists()
    source[2].write_bytes(before)
    result = subprocess.run(cmd, check=True, capture_output=True)
    assert json.loads(result.stdout)["manifest_sha256"] == sha256(inputs.read_bytes()).hexdigest()
    saved = output.read_bytes()
    assert subprocess.run(cmd, capture_output=True).returncode != 0
    assert output.read_bytes() == saved
