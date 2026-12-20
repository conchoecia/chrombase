"""Synthetic checks of Refgenie collection, sequence version and copy count handling."""

from base64 import urlsafe_b64encode
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import assembly_inventory as inv, registry_evidence as reg  # noqa: E402

GB = "GCA_000000031.1"
RF = "GCF_000000031.2"
DIGEST = "t" * 32


def _record(name, data):
    return dict(
        name=name,
        length=len(data),
        md5=hashlib.md5(data).hexdigest(),
        sha512t24u=urlsafe_b64encode(hashlib.sha512(data).digest()[:24]).decode("ascii"),
    )


def _inventory(tmp_path, seqs):
    report = tmp_path / "assembly.txt"
    report.write_text(
        f"# GenBank assembly accession: {GB}\n# RefSeq assembly accession: {RF}\n"
        + "# "
        + "\t".join(inv.COLUMNS)
        + "\n"
        + "one\tassembled-molecule\t1\tChromosome\tCM000003.1\t=\tNC_000003.2\tPrimary\t4\n"
        + "alt\tunplaced-scaffold\tna\tna\tAAAA01000001.2\t<>\tna\tPrimary\t4\n"
        + "MT\tassembled-molecule\tMT\tMitochondrion\tna\t<>\tNC_000004.1\tnon-nuclear\t3\n"
    )
    doc = dict(
        digest=DIGEST, n_sequences=len(seqs), total_length=sum(x["length"] for x in seqs), sequences=seqs
    )
    path = tmp_path / "metadata.json.gz"
    path.write_bytes(gzip.compress(json.dumps(doc).encode()))
    return report, path


def _compare(tmp_path, data, seqs, accession=GB):
    report, path = _inventory(tmp_path, seqs)
    out = io.StringIO()
    result = reg.compare(io.BufferedReader(io.BytesIO(data)), accession, report, path, DIGEST, out)
    return result, list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))


def test_registry_reordered_and_case_insensitive(tmp_path):
    a = _record("CM000003.1", b"ACCG")
    b = _record("AAAA01000001.2", b"GGGT")
    data = b">new label\nGgGT\n>other\naC\nCg\n"
    stats, rows = _compare(tmp_path, data, [b, a])
    assert stats["full_forward_match"] and stats["matched_bp"] == 8 and stats["matched_both"] == 2
    assert [x["local_ordinal"] for x in rows] == ["2", "1"]
    f = tmp_path / "local.fa.gz"
    f.write_bytes(gzip.compress(data))
    table = tmp_path / "links.tsv"
    cmd = [
        sys.executable,
        ROOT / "scripts/compare_assembly_contigs.py",
        "refgenie",
        f,
        GB,
        tmp_path / "assembly.txt",
        DIGEST,
        tmp_path / "metadata.json.gz",
        "--members",
        table,
    ]
    done = subprocess.run(cmd, check=True, capture_output=True)
    assert json.loads(done.stdout) == stats
    original = table.read_bytes()
    assert subprocess.run(cmd, capture_output=True).returncode == 2
    assert table.read_bytes() == original


def test_registry_copy_counts_and_missing_evidence(tmp_path):
    a = _record("CM000003.1", b"ACCG")
    b = _record("AAAA01000001.2", b"ACCG")
    stats, rows = _compare(tmp_path, b">a\nACCG\n", [a, b])
    assert stats["matched_sha512t24u"] == 1 and not stats["full_forward_match"]
    assert rows[1]["status"] == "unmatched"
    stats, rows = _compare(tmp_path, b">x\nACCG\n>y\nACCG\n", [a, dict(b, sha512t24u=None)])
    assert stats["unmatched_local"] == stats["unmatched_archive"] == 1
    assert rows[1]["status"] == "missing_digest"
    stats, rows = _compare(
        tmp_path,
        b">chr\nACCG\n>MT\nTTA\n",
        [_record("NC_000003.2", b"ACCG"), _record("NC_000004.1", b"TTA")],
        RF,
    )
    assert stats["full_forward_match"] and rows[1]["location"] == "Mitochondrion"


def test_registry_fails_closed(tmp_path):
    a = _record("CM000003.1", b"ACCG")
    for seqs in [
        [a, a],
        [dict(a, md5="b" * 32)],
        [dict(a, length=8)],
        [dict(a, sha512t24u="short")],
        [dict(a, name="CM000003.2", aliases=[{"alias": a["name"]}])],
    ]:
        with pytest.raises(ValueError):
            _compare(tmp_path, b">a\nACCG\n", seqs)
    report, path = _inventory(tmp_path, [a])
    for change in (dict(digest="x" * 32), dict(total_length=3), dict(n_sequences=2)):
        _, path = _inventory(tmp_path, [a])
        obj = json.loads(gzip.decompress(path.read_bytes()))
        obj.update(change)
        path.write_bytes(gzip.compress(json.dumps(obj).encode()))
        with pytest.raises(ValueError):
            reg.compare(io.BytesIO(), GB, report, path, DIGEST)
    for invalid in (b">x\nNNNN\n", b">y\nAA!T\n"):
        with pytest.raises(ValueError):
            _compare(tmp_path, invalid, [a])
