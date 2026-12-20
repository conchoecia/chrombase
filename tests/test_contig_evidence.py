"""Synthetic local assembly comparisons. No downloads or reference assemblies."""

import bz2
import csv
import gzip
import io
import json
import lzma
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import contig_evidence as ev  # noqa: E402


def profile(tmp_path, raw, name="left", gap=3, window=4):
    p = tmp_path / name
    stream = io.BufferedReader(io.BytesIO(raw))
    result = ev.save_profile(stream, p, min_gap=gap, window=window)
    data = ev.read_profile(p)
    assert data.stats == result
    return data


@pytest.mark.parametrize("pack", [bytes, gzip.compress, bz2.compress, lzma.compress])
def test_formats_case_reordering_and_duplicate_labels(tmp_path, pack):
    a = profile(tmp_path, pack(b">one description\r\nAgct\r\nAC\tGT\r\n>one\nTcGA\n"))
    b = profile(tmp_path, b">new\nTCGA\n>one\nAGCTACGT", "right")
    x = ev.compare(a, b)
    assert x["result"] == "same_sequences" and x["records"]["matched_bp"] == 12
    assert a.stats["lowercase"] == 2 and x["labels"]["unique_common"] == 0
    assert a.records[0].upper_md5 == b.records[1].raw_md5 != a.records[0].raw_md5


def test_orientation_ambiguity_codes_and_copy_number(tmp_path):
    left = profile(tmp_path, b">x\nACGTRYSWKMBDHVN\n>y\nACGTRYSWKMBDHVN")
    right = profile(tmp_path, b">y\nNBDHVKMWSRYACGT\n", "right")
    out = io.StringIO()
    partial = ev.compare(left, right, out)
    assert partial["result"] == "partial"
    assert partial["records"]["reverse"] == partial["records"]["ambiguous_copies"] == 1
    rows = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
    assert sorted(r["status"] for r in rows if r["kind"] == "record") == ["left_only", "reverse"]
    both = profile(tmp_path, b">a\nNBDHVKMWSRYACGT\n>b\nACGTRYSWKMBDHVN", "both")
    x = ev.compare(left, both)
    assert x["result"] == "same_sequences_up_to_strand"
    assert x["records"]["forward"] == x["records"]["reverse"] == 1


def test_blocks_separate_scaffold_paths_and_padding(tmp_path):
    a = profile(tmp_path, b">s\nNNNAAANNNACG\n>t\nCCCA")
    b = profile(tmp_path, b">a\nCGTNNNNNTTT\n>z\nCCCA", "b")
    c = profile(tmp_path, b">a\nCCCANNNAAA\n>z\nCGT", "c")
    d = profile(tmp_path, b">a\nAAANNACG\n>z\nCCCA", "d")
    assert ev.compare(a, b)["result"] == "same_blocks_different_gaps"
    assert ev.compare(a, c)["result"] == "same_blocks_different_paths"
    assert ev.compare(a, d)["result"] == "partial"
    assert a.stats["gaps"] == 2
    assert ev.compare(a, c)["blocks"]["matched_non_n"] == a.stats["non_n"] == 10
    z = profile(tmp_path, b">a\nNNNAAANNNACG\n>z\nCCCA", "z", gap=6)
    with pytest.raises(ValueError, match="same profiling"):
        ev.compare(a, z)


def test_matching_headers_and_samples_do_not_prove_identity(tmp_path):
    a = profile(tmp_path, b">s label\nAAAACCCCGGGGTTTTACAACGTA")
    b = profile(tmp_path, b">s label\nAAAATCCCGGGGTTTTACAACGTA", "b")
    x = ev.compare(a, b)
    assert x["result"] == "no_exact_sequence_or_block_match"
    assert x["labels"]["windows_tested"] == x["labels"]["windows_equal"] == 3
    assert x["labels"]["different"] == x["labels"]["identical_headers"] == 1
    assert x["records"]["matched_non_n"] == 0


def test_gap_only_records_and_windows(tmp_path):
    a = profile(tmp_path, b">one\nNNNNN\n>two\nACTGNNNNNNNNTCTC\n")
    assert a.stats["windows"] == 2 and a.stats["gaps"] == 2
    assert [x.start for x in a.windows] == [0, 12]


@pytest.mark.parametrize(
    "raw",
    [
        b"",
        b">s\n",
        b">s\nACT*\n",
        b"A\n>b\nC",
        b">\nA",
        b">a\n>bad\nACGT",
        b">one\nAA>two\nCA",
        b">one\nNNNN",
    ],
)
def test_invalid_inputs_do_not_leave_profiles(tmp_path, raw):
    with pytest.raises(ValueError):
        profile(tmp_path, raw)
    assert not list(tmp_path.iterdir())


def test_truncation_and_inconsistent_profile(tmp_path):
    profile(tmp_path, b">s\nACGTNNNNACGA")
    p = tmp_path / "left"
    rows = gzip.decompress(p.read_bytes()).decode().splitlines(keepends=True)
    variants = [
        rows[:-1],
        rows + rows[-1:],
        rows[:2] + rows[3:],
        rows[:1] + rows[2:],
        [s.replace('"bp":12', '"bp":13') for s in rows],
        [s.replace("block\t1\ts\t8", "block\t1\ts\t7") for s in rows],
    ]
    for i, lines in enumerate(variants):
        altered = tmp_path / f"copy{i}"
        altered.write_bytes(gzip.compress("".join(lines).encode()))
        with pytest.raises(ValueError):
            ev.read_profile(altered)
    with pytest.raises(FileExistsError):
        profile(tmp_path, b">new\nTCTA")
    assert ev.read_profile(p).stats["bp"] == 12


def test_diff_flanks_and_capped_runs():
    a = bytearray(b"A" * 66000)
    b = a[:]
    b[0] = b[65535] = b[65536] = b[-1] = ord("T")
    d = ev.differences(("r", a), ("q", b), limit=2)
    assert d["run_count"] == 3 and d["unequal_bp"] == 4
    assert d["first_intervals"] == [[0, 1], [65535, 65537]]
    span = ev.differences(("r", b"ACGCT"), ("q", b"ACGTCT"))
    assert span["left_span"] == [3, 3] and span["right_oriented_span"] == [3, 4]
    assert "unequal_bp" not in span
    assert ev.differences(("r", b"AACCG"), ("q", b"CGGTT"), True)["result"] == "same_sequence"


def test_cli(tmp_path):
    script = [sys.executable, str(ROOT / "scripts/compare_assembly_contigs.py")]

    def run(*args, raw=None, rc=0):
        proc = subprocess.run(script + list(args), capture_output=True, input=raw, cwd=tmp_path)
        assert proc.returncode == rc, proc.stderr
        if not rc:
            return json.loads(proc.stdout)

    data = b">a\nAGCG\n>b\nGCCA\n"
    (tmp_path / "a.fa").write_bytes(data)
    run("profile", "-", "x", "--expected-bp", "9", raw=data, rc=2)
    assert not (tmp_path / "x").exists()
    run("profile", "-", "x", "--expected-bp", "8", raw=data)
    run("profile", "a.fa", "y")
    assert run("compare", "x", "y", "--members", "pairs")["result"] == "same_sequences"
    run("compare", "x", "y", "--members", "pairs", rc=2)
    assert (tmp_path / "pairs").read_text().count("\n") == 5
    diff = run("diff", "a.fa", "a.fa", "--left-record", "1", "--right-record", "2")
    assert diff["unequal_bp"] == 3


def test_archive_versioned_members_and_missing_digests(tmp_path):
    from external_genomes import assembly_inventory as inv

    a = profile(tmp_path, b">other\nACGT\n>z\nTCCC\n")
    report = tmp_path / "report"
    gb = "GCA_000000011.2"
    rf = "GCF_000000011.1"
    report.write_text(
        f"# GenBank assembly accession: {gb}\n# RefSeq assembly accession: {rf}\n"
        + "# "
        + "\t".join(inv.COLUMNS)
        + "\n"
        + "x\tassembled-molecule\t1\tChromosome\tCM000001.2\t=\tNC_000001.2\tPrimary\t4\n"
        + "z\tunplaced-scaffold\tna\tna\tAAAB01000002.1\t<>\tna\tPrimary\t4\n"
    )
    assert inv.assembly_report(report, rf)[1][0].sequence_id == "NC_000001.2"
    assert len(inv.assembly_report(report, rf)[1]) == 1
    with pytest.raises(ValueError, match="version"):
        inv.assembly_report(report, "GCA_000000011.1")
    table = tmp_path / "ena"
    stem = gb.split(".")[0]
    table.write_text(
        "\t".join(inv.ENA)
        + "\n"
        + f"{stem}\tCM000001.2\t4\t{a.records[0].upper_md5}\n"
        + f"{stem}\tAAAB01000002.1\t4\t\n"
        + f"{stem}\tAAAB01000002.2\t4\t{a.records[1].upper_md5}\n"
        + f"GCA_000000099\tAAAB01000002.1\t4\t{a.records[1].upper_md5}\n"
    )
    name, entries = inv.assembly_report(report, gb)
    q = inv.compare_inventory(a, entries, inv.ena_checksums(table, name, entries))
    assert q["same_length_inventory"] and q["matched_name_length"] == 1
    assert q["available_md5"] == q["matched_md5"] == 1 and q["unmatched_md5"] == 0
    assert not q["full_forward_md5_match"]
    with table.open("a") as f:
        f.write(f"{stem}\tAAAB01000002.1\t4\t{a.records[1].upper_md5}\n")
    proc = subprocess.run(
        [
            sys.executable,
            str(ROOT / "scripts/compare_assembly_contigs.py"),
            "archive",
            "left",
            gb,
            "report",
            "--ena",
            "ena",
            "--members",
            "joined",
        ],
        check=True,
        capture_output=True,
        cwd=tmp_path,
    )
    assert json.loads(proc.stdout)["full_forward_md5_match"]
    assert (tmp_path / "joined").read_text().count("matched") == 2
    with table.open("a") as f:
        f.write(f"{stem}\tAAAB01000002.1\t4\t{a.records[0].upper_md5}\n")
    with pytest.raises(ValueError, match="conflicting"):
        inv.ena_checksums(table, name, entries)


def test_archive_cannot_reuse_a_digest(tmp_path):
    from external_genomes import assembly_inventory as inv

    a = profile(tmp_path, b">chr1\nATTT\n>chr2\nGGGG\n")
    entries = [
        inv.Sequence(f"chr{i}", "assembled-molecule", "Chromosome", f"CM00000{i}.1", 4, f"CM00000{i}.1")
        for i in (1, 2)
    ]
    result = inv.compare_inventory(a, entries, {r.genbank: a.records[0].upper_md5 for r in entries})
    assert result["matched_md5"] == result["unmatched_md5"] == 1
    assert not result["full_forward_md5_match"]


def test_stream_boundaries_and_long_unwrapped_lines():
    class Bounded(io.BytesIO):
        def readline(self, size=-1):
            assert 0 < size <= 1 << 20
            return super().readline(size)

    size = 1 << 20
    for shift in (-2, -1, 0, 1, 2):
        dna = b"C" * (size - 4 + shift)
        data = b">a\n" + dna + b"\n>next description\n" + b"G" * (size * 3)
        first, last = list(ev.records(Bounded(data)))
        assert first[2] == dna
        assert last[0] == b"next" and len(last[2]) == 3 * size
    with pytest.raises(ValueError, match="Misplaced"):
        list(ev.records(Bounded(b">x\n" + b"A" * (size - 3) + b">y\nC")))


def test_trace_segments_and_reuse(tmp_path):
    (tmp_path / "draft").write_bytes(b">d1\nAAACGGCCTT\n>d2\nGGGAA\n>d3\nTTCTA")
    (tmp_path / "chr").write_bytes(b">z\nAAACNNNAAGGCNNNTTCCCNNNGGCC")
    cmd = [
        sys.executable,
        str(ROOT / "scripts/compare_assembly_contigs.py"),
        "trace",
        "draft",
        "chr",
        "--min-gap",
        "3",
        "--min-segment",
        "4",
        "--members",
        "locations",
    ]
    info = json.loads(subprocess.check_output(cmd, cwd=tmp_path))
    assert info["blocks"] == {"segment": 3, "whole": 1}
    assert info["matched_bp"] == 18 and info["gap_bp"] == 9
    assert info["source_bp_used"] == 15 and info["repeated_source_bp"] == 3
    assert info["unused_source_bp"] == 5
    rows = list(csv.DictReader(io.StringIO((tmp_path / "locations").read_text()), delimiter="\t"))
    assert rows[1]["strand"] == "-" and rows[1]["draft_start"] == "5"
    assert rows[3]["strand"] == "?"


def test_trace_multiple_hits_and_limits():
    from external_genomes.trace_blocks import trace

    def f(dna):
        return io.BufferedReader(io.BytesIO(dna))

    draft = b">a\nTCAGGG\n>b\nTCAGGG\n>c\nACCTCA"
    seq = b">s\nTCAGGGNNNTCANNNACCNNA"
    result = trace(f(draft), f(seq), min_segment=3, min_gap=2)
    assert result["blocks"] == {
        "multiple_whole": 1,
        "multiple_segments": 1,
        "segment": 1,
        "below_minimum": 1,
    }
    assert result["unresolved_bp"] == 10 and result["matched_bp"] == 3
    capped = trace(f(draft), f(seq), min_segment=3, min_gap=2, search_bp=8)
    assert capped["blocks"]["search_limit"] == 2


def test_gap_tables_count_copies_join_adjacent_runs_and_include_ends(tmp_path):
    from external_genomes import assembly_inventory as inv, gap_evidence as ge

    a = profile(tmp_path, b">one\nNNNAAANNN\n>two\nAAANNNCCC\n>two\nAAANNNCCC\n")
    rows = [
        inv.Sequence("a", "scaffold", "na", "A.1", 9, "A.1"),
        inv.Sequence("b", "scaffold", "na", "B.1", 9, "B.1"),
        inv.Sequence("c", "scaffold", "na", "C.1", 9, "C.1"),
        inv.Sequence("d", "scaffold", "Mitochondrion", "D.1", 5, "D.1"),
    ]
    table = tmp_path / "gaps.gz"
    body = [
        "C.1\t7\t9\t3\tunknown\tna",
        "C.1\t1\t2\t2\tunknown\tna",
        "C.1\t3\t3\t1\tunknown\tna",
        "B.1\t4\t6\t3\tunknown\tna",
        "A.1\t4\t6\t3\twithin_scaffold\tpaired-ends",
        "D.1\t1\t2\t2\tunknown\tna",
    ]
    write = "\t".join(ge.HEADER) + "\n"
    table.write_bytes(gzip.compress((write + "\n".join(body) + "\n").encode()))
    members = io.StringIO()
    result = ge.compare(a, rows, table, "nuclear", members)
    assert result["all_layouts_agree"]
    assert result["gaps_on_matching_records"] == result["archive_gap_runs"] == 4
    assert result["ambiguous_archive_copies"] == 2
    assert result["shared_block_lengths"] == 5 and result["shared_block_bp"] == 15
    assert result["archive_excluded"] == 1
    lines = list(csv.DictReader(io.StringIO(members.getvalue()), delimiter="\t"))
    assert [r["archive"] for r in lines] == ["C.1", "A.1", "B.1"]
    assert not ge.compare(a, rows, table)["all_layouts_agree"]
    b = profile(tmp_path, b">one\nNNNCCCNNN\n>two\nCCCNNNTTT\n>two\nCNNNTTTTT\n", "right")
    partial = ge.compare(b, rows, table, "nuclear")
    assert partial["records_same_layout"] == 2 and not partial["all_layouts_agree"]
    assert not ev.compare(a, b)["records"]["complete"]


@pytest.mark.parametrize(
    "gaps",
    [
        "",
        "A.2\t3\t5\t3\tgap\tna\n",
        "A.1\t0\t5\t6\tgap\tna\n",
        "A.1\t3\t10\t8\tgap\tna\n",
        "A.1\t3\t5\t2\tgap\tna\n",
        "A.1\t3\t5\t3\tgap\tna\nA.1\t5\t6\t2\tgap\tna\n",
        "A.1\t3\t5\t3\tgap\tna",
    ],
)
def test_gap_table_refuses_wrong_versions_overlaps_and_short_reads(tmp_path, gaps):
    from external_genomes import assembly_inventory as inv, gap_evidence as ge

    a = profile(tmp_path, b">one\nAANNNCC\n")
    records = [inv.Sequence("a", "scaffold", "na", "A.1", 7, "A.1")]
    gap_file = tmp_path / "gaps"
    gap_file.write_text("\t".join(ge.HEADER) + "\n" + gaps)
    with pytest.raises(ValueError):
        ge.compare(a, records, gap_file)


def test_terminal_padding_and_altered_interior_gaps_are_separate(tmp_path):
    from external_genomes import assembly_inventory as inv, gap_evidence as ge

    a = profile(tmp_path, b">pad\nNNNAAANNNCCCNNN\n>inside\nAAANNNNCCC\n")
    records = [inv.Sequence(x, "scaffold", "na", f"{x}.1", 9, f"{x}.1") for x in "AB"]
    gap_file = tmp_path / "gaps"
    gap_file.write_text(
        "\t".join(ge.HEADER) + "\n" + "".join(f"{x}.1\t4\t6\t3\tgap\tna\n" for x in "AB")
    )
    result = ge.compare(a, records, gap_file)
    assert result["records_same_layout"] == 0 and not result["all_layouts_agree"]
    assert result["terminal_gap_bp"] == 6
    assert result["records_matching_after_terminal_trim"] == 1
    assert result["ordered_block_length_matches"] == 2


def scan_fixture(tmp_path, sequences):
    from hashlib import sha256

    path = tmp_path / "input.tsv"
    with path.open("w", newline="") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["id", "profile", "sha256"])
        for name, raw in sequences.items():
            profile(tmp_path, raw, name)
            writer.writerow([name, name, sha256((tmp_path / name).read_bytes()).hexdigest()])
    return path


def test_profile_scan_partial_records_reversals_layouts_and_duplicate_copies(tmp_path):
    from external_genomes import profile_scan

    rows = {
        "left": b">one\nACAA\n>two\nACAA\n",
        "copy": b">another\naCaA\n>same\nACAA\n",
        "rev": b">r1\nTTGT\n>r2\nTTGT\n",
        "gap": b">assembled\nACAANNNNNACAA\n",
        "once": b">single\nACAA\n",
        "other": b">unrelated\nCCGG\n",
    }
    manifest = scan_fixture(tmp_path, rows)
    out = io.StringIO()
    result = profile_scan.scan(manifest, out, 4)
    assert result == dict(profiles=6, pairs=15, leads=10, min_non_n=4)
    checks = list(csv.DictReader(io.StringIO(out.getvalue()), delimiter="\t"))
    hits = {(r["left_id"], r["right_id"]): r for r in checks}
    assert len(hits) == len(checks) == 10
    assert all(r["check_performed"] and r["result"] for r in checks)
    assert hits["copy", "left"]["result"] == "full_forward_candidate"
    assert hits["left", "rev"]["result"] == "full_strand_candidate"
    assert hits["left", "rev"]["shared_record_bp"] == "8"
    assert hits["gap", "left"]["result"] == "block_set_candidate"
    assert hits["gap", "left"]["shared_large_blocks"] == "2"
    single = hits["left", "once"]
    assert single["result"] == "shared_record_or_block"
    assert single["shared_large_records"] == "1" and single["shared_record_bp"] == "4"
    assert single["shared_large_blocks"] == "1" and single["shared_block_bp"] == "4"
    assert all("other" not in pair for pair in hits)
    # Full multiset checks are independent of the large-unit threshold.
    assert profile_scan.scan(manifest, io.StringIO(), 5)["leads"] == 6
    with pytest.raises(ValueError, match="Positive"):
        profile_scan.scan(manifest, io.StringIO(), 0)


def test_profile_scan_cli_uses_relative_paths_and_never_replaces_output(tmp_path):
    manifest = scan_fixture(tmp_path, {"a": b">a\nAAC\n", "b": b">b\nAAC\n"})
    dest = tmp_path / "matches.tsv"
    cmd = [
        sys.executable,
        str(ROOT / "scripts/compare_assembly_contigs.py"),
        "scan",
        str(manifest),
        "--matches",
        str(dest),
    ]
    result = subprocess.run(cmd, capture_output=True, text=True, check=True)
    assert json.loads(result.stdout)["leads"] == 1
    previous = dest.read_bytes()
    assert str(tmp_path) not in dest.read_text()
    assert subprocess.run(cmd, capture_output=True).returncode
    assert dest.read_bytes() == previous
    manifest.write_text(manifest.read_text().replace("\nb\t", "\na\t"))
    new_dest = tmp_path / "new.tsv"
    result = subprocess.run(cmd[:-1] + [str(new_dest)], capture_output=True, text=True)
    assert result.returncode and "distinct ID" in result.stderr
    assert not new_dest.exists()


def test_profile_scan_rejects_missing_or_changed_profile_evidence(tmp_path):
    from hashlib import sha256
    from external_genomes import profile_scan

    path = scan_fixture(tmp_path, {"a": b">a\nAAA\n"})
    with pytest.raises(ValueError, match="at least two"):
        profile_scan.scan(path, io.StringIO())
    profile(tmp_path, b">b\nAAA\n", "b", gap=4)
    with path.open("a") as f:
        f.write("b\tb\t" + sha256((tmp_path / "b").read_bytes()).hexdigest() + "\n")
    with pytest.raises(ValueError, match="same profiling"):
        profile_scan.scan(path, io.StringIO())
    (tmp_path / "a").write_bytes(b"changed")
    with pytest.raises(ValueError, match="checksum"):
        profile_scan.scan(path, io.StringIO())
