import csv
import gzip
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import screen_nuclear
from nuclear import exclusion


def test_missing_or_ambiguous_sequence_report(tmp_path, monkeypatch):
    a, b = "GCF_000000001.1", "GCA_000000002.1"
    intake = tmp_path / "intake.tsv"
    intake.write_text("Assembly Accession\tAssembly Level\tAssembly Stats Total Sequence Length\n" +
                      a + "\tComplete Genome\t\n" + b + "\tChromosome\t20\n")
    outputs = [tmp_path / name for name in ["screen", "coverage", "groups", "map"]]
    row = {"assembly_accession": a, "role": "assembled-molecule", "chr_name": "1",
           "refseq_accession": "NC_1.1", "length": 12}
    def fetch(datasets, args, dest):
        dest.write_text(json.dumps(row) + "\n" if args[0] == "--inputfile" else "")
    monkeypatch.setattr(screen_nuclear, "query", fetch)
    screen_nuclear.screen(intake, outputs[0], "datasets", *outputs[1:])
    with outputs[0].open() as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    assert [r["nuclear_screen"] for r in rows] == ["sequence report unavailable", "nuclear"]
    with outputs[1].open() as file:
        coverage = list(csv.DictReader(file, delimiter="\t"))
    assert coverage[1]["coverage_status"] == "unknown denominator"
    assert exclusion(dict(row,chr_name=None)) == "no assigned chromosome"
    # An accession returned in place of a superseded version is a data error.
    monkeypatch.setattr(screen_nuclear, "query", lambda datasets, args, dst: dst.write_text(json.dumps(row)+"\n"))
    with pytest.raises(ValueError,match="Unexpected accession"):
        screen_nuclear.screen(intake, outputs[0], "datasets", *outputs[1:])


def test_cli_distinguishes_unavailable_reports_and_transport_errors(tmp_path, monkeypatch):
    monkeypatch.setattr(screen_nuclear.time, "sleep", lambda _: None)
    tool = tmp_path / "datasets"
    report = tmp_path / "report"
    tool.write_text('#!/bin/sh\necho "Error: No accessions match current filters" >&2\nexit 1\n')
    tool.chmod(0o755)
    screen_nuclear.query(tool, ["GCA_1.1"], report)
    assert report.read_text() == ""
    tool.write_text('#!/bin/sh\necho "Error: server timeout" >&2\nexit 1\n')
    with pytest.raises(RuntimeError,match="timeout"):
        screen_nuclear.query(tool, ["GCA_1.1"], report)


def test_historical_retry_uses_only_the_requested_accession_version(tmp_path, monkeypatch):
    accession = "GCF_000000001.1"
    intake = tmp_path / "intake.tsv"
    intake.write_text("Assembly Accession\tAssembly Level\tAssembly Stats Total Sequence Length\n" +
                      accession + "\tComplete Genome\t20\n")
    outputs = [tmp_path / name for name in ["status", "coverage", "groups", "map"]]
    calls = []
    def fetch(datasets, args, dest):
        calls.append(args)
        row = dict(assembly_accession=accession, role="assembled-molecule", length=20,
                   chr_name="MT", refseq_accession="NC_1.1")
        newer = dict(row, assembly_accession="GCF_000000001.2", chr_name="1")
        reply = [newer] if args[0] == "--inputfile" else [newer, row]
        dest.write_text("\n".join(map(json.dumps, reply)) + "\n")
    monkeypatch.setattr(screen_nuclear, "query", fetch)
    screen_nuclear.screen(intake, outputs[0], "datasets", *outputs[1:])
    assert calls[1] == [accession, "--assembly-version", "all"]
    assert outputs[0].read_text().splitlines()[1] == f"{accession}\torganelle"



def test_transient_batch_retry_discards_partial_response(tmp_path, monkeypatch):
    from subprocess import CompletedProcess
    monkeypatch.setattr(screen_nuclear.time, "sleep", lambda _: None)
    gateway = 'Error: [gateway] Post "https://api.example/sequence_reports": giving up after 11 attempt(s)'
    attempts = iter([(1, "partial", "HTTP 503"), (1, "partial", gateway), (0, "complete", "")])
    def run(command, stdout, **kwargs):
        code, data, message = next(attempts)
        stdout.write(data)
        return CompletedProcess(command, code, stderr=message)
    monkeypatch.setattr(screen_nuclear.subprocess, "run", run)
    report = tmp_path / "report"
    screen_nuclear.query("datasets", ["GCA_1.1"], report)
    assert report.read_text() == "complete"


def test_cached_results_are_reused_and_unavailable_ones_are_asked_again(tmp_path, monkeypatch):
    a, b = "GCA_000000001.1", "GCA_000000002.1"
    intake = tmp_path / "intake.tsv"
    intake.write_text("Assembly Accession\tAssembly Level\tAssembly Stats Total Sequence Length\n" +
                      a + "\tChromosome\t30\n" + b + "\tChromosome\t20\n")
    cache = tmp_path / "cache"
    rows = [dict(assembly_accession=a, role="assembled-molecule", chr_name="1",
                 genbank_accession="CM1.1", length=20),
            dict(assembly_accession=a, role="unplaced-scaffold", chr_name="Un",
                 genbank_accession="JA1.1", length=10)]
    calls = []
    def fetch(datasets, args, dest):
        asked = Path(args[1]).read_text().split() if args[0] == "--inputfile" else [args[0]]
        calls.append(asked)
        if args[0] != "--inputfile":
            asked = []
        dest.write_text("".join(json.dumps(r) + "\n" for r in rows if r["assembly_accession"] in asked))
    monkeypatch.setattr(screen_nuclear, "query", fetch)

    def run(name, intake=intake):
        outputs = [tmp_path / name / f for f in ["status", "coverage", "groups", "map"]]
        outputs[0].parent.mkdir()
        screen_nuclear.screen(intake, outputs[0], "datasets", *outputs[1:], cache=cache)
        return [o.read_text() for o in outputs]

    first = run("first")
    assert calls == [[a, b], [b]]
    rule = screen_nuclear.rule_fingerprint()
    kept = screen_nuclear.cached_result(cache / rule, a)
    assert kept == cache / rule / "GCA" / "000" / f"{a}.json.gz"
    assert kept.exists() and not screen_nuclear.cached_result(cache / rule, b).exists()
    assert list(cache.rglob(".*.tmp")) == []
    # Only the result is kept, not NCBI's report.
    assert "JA1.1" not in gzip.open(kept, "rt").read()
    calls.clear()
    second = run("second")
    # Only the unavailable report is requested again; the cached result is reused.
    assert calls == [[b], [b]]
    assert second == first
    assert first[0].splitlines()[1:] == [f"{a}\tnuclear", f"{b}\tsequence report unavailable"]
    # The coverage of the reported assembly length follows the current intake table.
    later = tmp_path / "later.tsv"
    later.write_text(intake.read_text().replace(a + "\tChromosome\t30", a + "\tChromosome\t40"))
    third = run("third", later)
    assert "\t40\t0.5\tok\t" in third[1]
    # A changed selection rule starts a new folder instead of reusing old results.
    monkeypatch.setattr(screen_nuclear, "rule_fingerprint", lambda: "changedrule")
    calls.clear()
    run("fourth")
    assert calls[0] == [a, b]


def test_invalid_batch_report_is_asked_for_alone_before_it_is_believed(tmp_path, monkeypatch):
    a, b = "GCA_000000001.1", "GCA_000000002.1"
    intake = tmp_path / "intake.tsv"
    intake.write_text("Assembly Accession\tAssembly Level\tAssembly Stats Total Sequence Length\n" +
                      a + "\tChromosome\t20\n" + b + "\tChromosome\t20\n")
    rows = {acc: dict(assembly_accession=acc, role="assembled-molecule", chr_name="1",
                      genbank_accession=f"CM{n}.1", length=20) for n, acc in enumerate([a, b])}
    calls = []
    def fetch(datasets, args, dest):
        calls.append(args[0])
        if args[0] == "--inputfile":
            # The batch repeats both assemblies' first record.
            dest.write_text("".join(json.dumps(rows[x]) + "\n" for x in [a, a, b, b]))
        else:
            # Alone, a's report is correct and b's still repeats.
            dest.write_text((json.dumps(rows[args[0]]) + "\n") * (1 if args[0] == a else 2))
    monkeypatch.setattr(screen_nuclear, "query", fetch)
    cache = tmp_path / "cache"
    outputs = [tmp_path / name for name in ["screen", "coverage", "groups", "map"]]
    screen_nuclear.screen(intake, outputs[0], "datasets", *outputs[1:], cache=cache)
    assert calls == ["--inputfile", a, b]
    status = outputs[0].read_text().splitlines()[1:]
    assert status == [f"{a}\tnuclear",
                      f"{b}\tinvalid sequence report: Missing or repeated sequence accession for {b}: CM1.1"]
    # An error the assembly's own request reproduces is kept like any other result.
    rule = cache / screen_nuclear.rule_fingerprint()
    assert screen_nuclear.cached_result(rule, b).exists()
