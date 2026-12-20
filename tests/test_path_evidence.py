"""Checks of explicit component paths using small synthetic inputs."""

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
from external_genomes import contig_evidence as ev, path_evidence as paths  # noqa: E402


LAYOUT = b""">one:::fragment_1 1 3
>one:::fragment_2:::gap 2 2
>one:::fragment_3 3 2
>two 4 3
>three 5 2
>hic_gap_6 6 3
1 6 -4
-3
5
"""
DRAFT = b">one notes\naAcNNtg\n>two\nACG\n>three\nCA\n>unused\nRY\n"
PRODUCT = b">renamed\nca\n>joined\nAACNNNCGT\n>duplicate\nCA\n"


def profile(tmp_path, data=PRODUCT):
    path = tmp_path / "product.tsv.gz"
    ev.save_profile(io.BufferedReader(io.BytesIO(data)), path)
    return ev.read_profile(path)


def run(tmp_path, draft=DRAFT, product=PRODUCT, layout=LAYOUT):
    buffer = io.StringIO()
    graph = paths.read_layout(io.BytesIO(layout))
    info = paths.verify(profile(tmp_path, product), graph, io.BytesIO(draft), buffer)
    members = list(csv.DictReader(io.StringIO(buffer.getvalue()), delimiter="\t"))
    return info, members


def test_signed_paths_consume_repeated_copies_and_preserve_unplaced_counts(tmp_path):
    info, rows = run(tmp_path)
    assert info["result"] == "all_product_paths_verified"
    assert info["paths"] == info["matched"] == info["product_records"] == 3
    assert info["matched_bp"] == info["product_bp"] == info["layout_bp"] == 13
    assert info["unplaced_component_bp"] == 2
    assert info["draft_records_outside_layout"] == 1
    assert info["gap_bp"] == 3
    assert info["reversed_pieces"] == info["repeated_product_matches"] == 2
    assert info["layout_sha256"] == hashlib.sha256(LAYOUT).hexdigest()
    assert [r["product_ordinal"] for r in rows] == ["2", "1", "3"]
    assert rows[0]["sha256"] == hashlib.sha256(b"AACNNNCGT").hexdigest()
    assert info["check_performed"] and info["scope"]


def test_gap_reuse_and_reverse_ambiguity_codes(tmp_path):
    layout = b">q 1 3\n>hic_gap 2 1\n>r 3 1\n2 -1 2 3\n"
    info, _ = run(tmp_path, b">q\nRKB\n>r\nA\n", b">p\nNVMYNA\n", layout)
    assert info["matched"] == 1 and info["gap_bp"] == 2


@pytest.mark.parametrize(
    "bad, outcome",
    [
        (PRODUCT.replace(b"AAC", b"AAT"), "no_matching_digest"),
        (PRODUCT.replace(b"NNN", b"N"), "no_matching_length"),
        (PRODUCT.replace(b"CGT", b"ACG"), "no_matching_digest"),
        (PRODUCT.split(b">duplicate")[0], "copy_count_exceeded"),
    ],
)
def test_different_bases_gap_strand_and_missing_copy(tmp_path, bad, outcome):
    info, rows = run(tmp_path, product=bad)
    assert info["result"] == "incomplete_path_match" and info["unmatched_paths"] == 1
    assert outcome in {r["status"] for r in rows}
    assert info["unmatched_product"] == int(outcome != "copy_count_exceeded")


def test_extra_product_copy_kept_in_output(tmp_path):
    info, rows = run(tmp_path, product=PRODUCT + b">extra\nCA\n")
    assert info["unmatched_paths"] == 0
    assert info["unmatched_product"] == 1
    assert rows[-1]["status"] == "product_only"
    assert rows[-1]["product_ordinal"] == "4"


@pytest.mark.parametrize(
    "bad",
    [
        b"",
        b">one 1 5\n",
        b">one 1 5\n0\n",
        b">one 1 5\n-2\n",
        b">one 1 5\n0_1\n",
        b">one 1 0_5\n1\n",
        b">one 1 5\n1\n-1\n",
        b">one 1 5\n1\n>two 2 4\n",
        b">one 1 5\n>one 2 4\n1\n",
        b">one 1 5\n>one:::part 2 4\n1\n",
        b">one:::a 1 2\n>two 2 1\n>one:::b 3 1\n1\n",
        b">one 1 0\n1\n",
        b">one 2 5\n1\n",
        b">hic_gap 1 3\n1\n",
    ],
)
def test_unsafe_or_incomplete_layout(bad):
    with pytest.raises(ValueError):
        paths.read_layout(io.BytesIO(bad))


@pytest.mark.parametrize(
    "draft",
    [
        DRAFT.replace(b"one", b"other"),
        DRAFT.replace(b"NN", b"N"),
        DRAFT + b">one\nAACNNTG\n",
        DRAFT.replace(b"ACG", b"AC!"),
        DRAFT + b">hic_gap_6\nNNN\n",
        DRAFT + b">other:::unparsed\nAC\n",
    ],
)
def test_missing_truncated_ambiguous_or_invalid_draft(tmp_path, draft):
    with pytest.raises(ValueError):
        run(tmp_path, draft=draft)


def test_cli_gzip_stdin_and_exclusive_member_output(tmp_path):
    profile(tmp_path)
    layout = tmp_path / "paths.assembly.gz"
    layout.write_bytes(gzip.compress(LAYOUT))
    target = tmp_path / "results.tsv"
    cmd = [
        sys.executable,
        str(ROOT / "scripts" / "compare_assembly_contigs.py"),
        "paths",
        str(tmp_path / "product.tsv.gz"),
        str(layout),
        "-",
        "--members",
        str(target),
    ]
    first = subprocess.run(cmd, input=gzip.compress(DRAFT), capture_output=True, check=True)
    assert json.loads(first.stdout)["matched"] == 3
    contents = target.read_bytes()
    assert b"AACNNNCGT" not in contents
    assert subprocess.run(cmd, input=DRAFT, capture_output=True).returncode != 0
    assert target.read_bytes() == contents
    assert sorted(p.name for p in tmp_path.iterdir()) == [
        "paths.assembly.gz",
        "product.tsv.gz",
        "results.tsv",
    ]
