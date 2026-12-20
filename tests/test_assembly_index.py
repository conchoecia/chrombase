"""Name and length comparisons from local .fai files. No reference sequence required."""

import csv
import gzip
import io
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import assembly_inventory as inv  # noqa: E402


GB = "GCA_000000011.2"
ROW = "chr1\t12\t6\t12\t13\n"
INDEX = ROW + "SCA000001.1\t6\t32\t6\t7\n"


def reference():
    return [
        inv.Sequence(
            "chr1", "assembled-molecule", "Chromosome", "CM000001.2", 12, "", "Primary Assembly"
        ),
        inv.Sequence("unit", "unplaced-scaffold", "na", "SCA000001.1", 6, "", "Primary Assembly"),
        inv.Sequence("MT", "assembled-molecule", "Mitochondrion", "M00001.1", 4, "", "non-nuclear"),
        inv.Sequence("aux", "unplaced-scaffold", "na", "SCA000002.1", 5, "", "non-nuclear"),
        inv.Sequence("alt", "alt-scaffold", "na", "SCA000003.1", 7, "", "ALT_REF_LOCI_1"),
    ]


@pytest.mark.parametrize("compress", [False, True])
def test_index_preserves_scope_and_names(tmp_path, compress):
    p = tmp_path / ("local.fai.gz" if compress else "local.fai")
    p.write_bytes(gzip.compress(INDEX.encode()) if compress else INDEX.encode())
    records = inv.read_index(p)
    entries = reference()
    full = inv.compare_index(records, entries)
    assert (full["archive_records"], full["archive_bp"]) == (5, 34)
    assert not full["same_length_inventory"] and full["equal_length_records"] == 2
    assert full["matched_name_length"] == full["matched_accession_length"] == 1
    assert full["sequence_comparison"] == "untested"
    nuclear = inv.compare_index(records, entries, "nuclear")
    assert (nuclear["archive_records"], nuclear["archive_excluded_bp"]) == (3, 9)
    assert not nuclear["same_length_inventory"]
    primary = inv.compare_index(records, entries, "primary")
    assert primary["same_length_inventory"] and primary["archive_excluded_records"] == 3
    placed = inv.compare_index(records[:1], entries, "placed")
    assert placed["same_length_inventory"] and placed["archive_excluded_bp"] == 22
    with pytest.raises(ValueError, match="Empty"):
        inv.compare_index(records, entries[1:], "placed")
    with pytest.raises(ValueError, match="scope"):
        inv.compare_index(records, entries, "subset")


def test_repeated_lengths_do_not_assign_records():
    records = [inv.IndexEntry("A", 12), inv.IndexEntry("B", 12), inv.IndexEntry("C", 6)]
    out = io.StringIO()
    r = inv.compare_index(records, reference()[:2], members=out)
    assert (r["equal_length_records"], r["equal_length_bp"]) == (2, 18)
    assert r["unique_shared_lengths"] == 1 and r["matched_name_length"] == 0
    assert not r["same_length_inventory"]
    rows = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
    assert len(rows) == 5
    assert all(
        (x["index_copies"], x["archive_copies"], x["unique_length"]) == ("2", "1", "0")
        for x in rows
        if x["bp"] == "12"
    )
    assert all(not x["sequence_id"] for x in rows[:3])


@pytest.mark.parametrize(
    "data",
    [
        "",
        ">seq\nACGT\n",
        ROW.rstrip(),
        ROW + "chr1\t6\t30\t6\t7\n",
        ROW + "bad name\t3\t40\t3\t4\n",
        ROW + "b\t5\t14\t5\t6\n",
        "b\t4\t3\t0\t1\n",
        "b\t7\t3\t4\t4\n",
        "b\t0\t3\t4\t5\n",
        "b\t-1\t3\t4\t5\n",
        "b\t3\t3\t3\t6\n",
        "b\t3\t3\t3\t4\t7\n",
    ],
)
def test_index_rejects_malformed_rows(tmp_path, data):
    path = tmp_path / "broken.fai"
    path.write_text(data)
    with pytest.raises(ValueError):
        inv.read_index(path)


def test_index_command_checks_release_and_totals_before_publication(tmp_path):
    (tmp_path / "archive").write_text(
        f"# GenBank assembly accession: {GB}\n# "
        + "\t".join(inv.COLUMNS)
        + "\n"
        + "chr1\tassembled-molecule\t1\tChromosome\tCM000001.2\t<>\tna\tPrimary Assembly\t12\n"
    )
    (tmp_path / "local.fai").write_text(ROW)
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "compare_assembly_contigs.py"),
        "index",
        "local.fai",
        GB,
        "archive",
        "--members",
        "review.tsv",
    ]
    out = tmp_path / "review.tsv"
    for extra in (["--expected-bp", "11"], ["--expected-records", "2"]):
        result = subprocess.run(cmd + extra, cwd=tmp_path, capture_output=True)
        assert result.returncode and not out.exists()
    result = subprocess.run(
        cmd + ["--scope", "primary", "--expected-bp", "12", "--expected-records", "1"],
        cwd=tmp_path,
        capture_output=True,
        check=True,
    )
    result = json.loads(result.stdout)
    assert result["accession"] == GB and result["same_length_inventory"]
    old = out.read_bytes()
    assert subprocess.run(cmd, cwd=tmp_path, capture_output=True).returncode
    assert out.read_bytes() == old


@pytest.mark.parametrize("width", [0, 4, 6, 60])
@pytest.mark.parametrize("eol", [b"\n", b"\r\n"])
def test_plain_fasta_prediction_counts_each_record_separately(width, eol):
    rows = reference()[:2]
    rows[1] = rows[1]._replace(name="unit_β")
    expected = bytearray()
    for row in rows:
        expected += b">" + row.name.encode() + eol
        chunk = width or row.bp
        for i in range(0, row.bp, chunk):
            expected += b"A" * min(chunk, row.bp - i) + eol
    r = inv.fasta_size(rows, len(expected), width=width, crlf=eol == b"\r\n")
    assert r["size_agrees"] and r["predicted_bytes"] == len(expected)
    assert r["observed_minus_predicted"] == 0
    assert r["sequence_comparison"] == "untested"
    assert r["bp"] == 18 and r["records"] == 2


def test_fasta_size_subset_and_format_are_explicit():
    ref = reference()
    ref[0] = ref[0]._replace(molecule="1")
    n = len(b">1\nAAAAAAAAAAAA\n")
    fit = inv.fasta_size(ref, n, "placed", "molecule")
    assert fit["size_agrees"] and fit["archive_excluded_records"] == 4
    assert fit["archive_excluded_bp"] == 22
    other = inv.fasta_size(ref, n, "placed", "name")
    assert other["observed_minus_predicted"] == -3
    assert not other["size_agrees"]
    for kw in ({"width": -1}, {"scope": "invented"}, {"header": "molecule"}):
        with pytest.raises(ValueError):
            inv.fasta_size(ref, n, **kw)
    with pytest.raises(ValueError, match="identifier"):
        inv.fasta_size(reference(), n, "placed", "molecule")
    with pytest.raises(ValueError):
        inv.fasta_size(ref, 0)


def test_fasta_size_cli_binds_accession(tmp_path):
    path = tmp_path / "assembly_report.txt"
    path.write_text(
        f"# GenBank assembly accession: {GB}\n# "
        + "\t".join(inv.COLUMNS)
        + "\n"
        + "Chr1\tassembled-molecule\t1\tChromosome\tCM000001.2\t<>\tna\tPrimary Assembly\t5\n"
    )
    size = len(b">CM000001.2\nAAA\nAA\n")
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "compare_assembly_contigs.py"),
        "size",
        GB,
        str(path),
        str(size),
        "--width",
        "3",
        "--header",
        "accession",
    ]
    out = json.loads(subprocess.check_output(cmd, cwd=tmp_path))
    assert out["accession"] == GB and out["size_agrees"]
    cmd[3] = "GCA_000000011.1"
    assert subprocess.run(cmd, cwd=tmp_path, capture_output=True).returncode
