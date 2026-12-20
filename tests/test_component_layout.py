"""Synthetic component placements from profiles. No network or genome fixtures."""

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import component_layout, contig_evidence  # noqa: E402


def profile(path, fasta, gap=3):
    with io.BufferedReader(io.BytesIO(fasta)) as stream:
        contig_evidence.save_profile(stream, path, min_gap=gap, window=4)
    return contig_evidence.read_profile(path)


def test_complete_placement(tmp_path):
    # The first component is reversed. Existing terminal Ns belong to it.
    old = profile(tmp_path / "old", b">a\nNNNACGNNNNAACNNN\n>b\nTACCA\n>b\nCCA\n")
    new = profile(tmp_path / "new", b">z\nTGG\n>x\nNNNGTTNNNNCGTNNNNNNNNTACCA\n")
    buf = io.StringIO()
    result = component_layout.place(new, old, buf)
    assert result["result"] == "complete_component_placement"
    assert result["components"] == 3 and result["blocks"] == 4
    assert result["joined_components"] == 2 and result["joined_records"] == 1
    assert result["singleton_records"] == 1 and result["reversed_components"] == 2
    assert result["added_gap_bp"] == 5 and result["introduced_gaps_by_length"] == {5: 1}
    rows = list(csv.DictReader(io.StringIO(buf.getvalue()), delimiter="\t"))
    assert [r["component_ordinal"] for r in rows] == ["3", "1", "2"]
    assert [r["strand"] for r in rows] == ["-", "-", "+"]
    assert [(r["start"], r["end"]) for r in rows] == [("0", "3"), ("0", "16"), ("21", "26")]
    assert rows[-1]["preceding_gap_bp"] == "5"


@pytest.mark.parametrize(
    "old,new,error",
    [
        (b">a\nACC\n>b\nGGT", b">z\nACCNNNGGT", "Repeated block"),
        (b">a\nACGT", b">z\nACGT", "Ambiguous component"),
        (b">a\nNNNN\n>b\nACC", b">z\nNNNN\n>y\nACC", "no usable blocks"),
        (b">a\nACC\n>b\nAAA", b">z\nACC", "Different block counts"),
        (b">a\nACC\n>b\nAAA", b">z\nACCNNNACC", "reused component"),
        (b">a\nACC\n>b\nAAA", b">z\nACCNNNCCC", "Missing"),
        (b">a\nACCNNNAAC\n>b\nAAG", b">z\nACCNNNAAGNNNAAC", "Changed block"),
        (b">a\nACCNNNAAC", b">z\nACCNNNNAAC", "internal gap"),
        (b">a\nACC\n>b\nAAC", b">z\nNNNACCNNNAAC", "leading gap"),
        (b">a\nACC\n>b\nAAC", b">z\nACCNNNAACNNN", "trailing gap"),
        (b">a\nACCNNN\n>b\nNNNAAC", b">z\nACCNNNAAC", "Overlapping"),
        (b">a\nACCNNNAAC", b">z\nACC\n>x\nAAC", "More assembled"),
        (b">a\nACC", b">z\nACCNNN", "Singleton"),
    ],
)
def test_inconclusive_writes_no_placements(tmp_path, old, new, error):
    output = io.StringIO()
    original = profile(tmp_path / "old", old)
    assembled = profile(tmp_path / "new", new)
    with pytest.raises(ValueError, match=error):
        component_layout.place(assembled, original, output)
    assert output.getvalue() == ""


def test_same_threshold_required(tmp_path):
    a = profile(tmp_path / "a", b">a\nGTCAA")
    b = profile(tmp_path / "b", b">b\nGTCAA", gap=4)
    with pytest.raises(ValueError, match="minimum gap"):
        component_layout.place(a, b)


def test_cli_writes_only_new_files(tmp_path):
    first, second, dest = (tmp_path / i for i in ["combined", "parts", "output.tsv"])
    profile(first, b">z\nAAGCNNNTTA")
    profile(second, b">a\nAAGC\n>b\nTTA")
    cmd = [
        sys.executable,
        str(ROOT / "scripts/compare_assembly_contigs.py"),
        "layout",
        str(first),
        str(second),
        "--members",
        str(dest),
    ]
    result = json.loads(subprocess.check_output(cmd, text=True))
    assert result["components"] == 2 and result["check_performed"]
    saved = dest.read_bytes()
    assert len(saved.splitlines()) == 3
    assert subprocess.run(cmd, capture_output=True, check=False).returncode != 0
    assert dest.read_bytes() == saved
    dest.unlink()
    assert (
        subprocess.run(
            cmd[:3] + [str(second), str(first), "--members", str(dest)],
            capture_output=True,
            check=False,
        ).returncode
        != 0
    )
    assert not dest.exists()
