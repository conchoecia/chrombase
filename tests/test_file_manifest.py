"""Checks on small synthetic NCBI-style text manifests."""

import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import zlib

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from external_genomes import assembly_inventory, file_manifest  # noqa: E402


GB = "GCA_000000081.1"
RF = "GCF_000000081.2"
STEM = GB + "_synthetic_v1"
CONTENT = b">one\nACGT\n"
DIGEST = hashlib.md5(CONTENT).hexdigest()


def fixture_files(tmp_path, form="plain", compressed=False):
    data = (
        f"# GenBank assembly accession: {GB}\n# RefSeq assembly accession: {RF}\n"
        + "# " + "\t".join(assembly_inventory.COLUMNS) + "\n"
        + "one\tassembled-molecule\t1\tChromosome\tZZ100001.1\t=\tNC_001122.1\tPrimary Assembly\t4\n"
    ).encode()
    report = tmp_path / ("cached.txt.gz" if compressed else "cached.txt")
    report.write_bytes(gzip.compress(data) if compressed else data)
    path = tmp_path / "checksums.txt"
    suffix = "" if form == "plain" else ".gz"
    entries = [
        ("_assembly_report.txt", data),
        ("_cds_from_genomic.fna" + suffix, b"other"),
        ("_genomic.fna" + suffix, CONTENT if not suffix else gzip.compress(CONTENT, mtime=0)),
    ]
    lines = [file_manifest.HEADER] if form == "plain" else []
    for label, raw in entries:
        name = "./" + STEM + label
        md5 = hashlib.md5(raw).hexdigest()
        if form == "plain":
            lines.append(f"{name}\t{md5}\t{zlib.crc32(raw):08x}\t{len(raw)}")
        else:
            lines.append(f"{md5}  {name}")
    path.write_text("\n".join(lines) + "\n")
    return report, path


def test_plain_manifest_checks_both_report_and_genome(tmp_path):
    report, m = fixture_files(tmp_path, compressed=True)
    result = file_manifest.compare(GB, report, m, "plain", DIGEST.upper(), len(CONTENT))
    assert result["result"] == "matching_md5"
    assert result["archive_file"] == STEM + "_genomic.fna"
    assert result["size_match"] and result["archive_bytes"] == len(CONTENT)
    conflict = file_manifest.compare(GB, report, m, "plain", DIGEST, len(CONTENT) + 1)
    assert conflict["result"] == "size_conflict" and not conflict["size_match"]
    other = file_manifest.compare(GB, report, m, "plain", "a" * 32)
    assert other["result"] == "different_md5" and other["size_match"] is None


def test_gzip_cli_compares_compressed_digest(tmp_path):
    report, m = fixture_files(tmp_path, "gzip")
    digest = hashlib.md5(gzip.compress(CONTENT, mtime=0)).hexdigest()
    out = subprocess.check_output(
        [sys.executable, str(ROOT / "scripts/compare_assembly_contigs.py"),
         "manifest", GB, str(report), str(m), digest, "--form", "gzip", "--bytes", "40"],
        text=True, cwd=tmp_path
    )
    result = json.loads(out)
    assert result["result"] == "matching_md5"
    assert result["archive_file"] == STEM + "_genomic.fna.gz"
    assert result["archive_bytes"] is None and result["size_match"] is None
    assert file_manifest.compare(GB, report, m, "gzip", DIGEST)["result"] == "different_md5"


@pytest.mark.parametrize("form", ["gzip", "plain"])
def test_report_binding_and_representation(tmp_path, form):
    report, m = fixture_files(tmp_path, form)
    for accession in (RF, GB[:-1] + "2", GB.split(".")[0]):
        with pytest.raises(ValueError):
            file_manifest.compare(accession, report, m, form, DIGEST)
    wrong = "gzip" if form == "plain" else "plain"
    with pytest.raises(ValueError):
        file_manifest.compare(GB, report, m, wrong, DIGEST)
    report.write_bytes(report.read_bytes().replace(b"one\t", b"two\t"))
    with pytest.raises(ValueError, match="does not match"):
        file_manifest.compare(GB, report, m, form, DIGEST)


@pytest.mark.parametrize("issue", ["duplicate", "nested", "missing", "wrong_stem", "bad_md5",
                                   "bad_crc", "changed_crc", "zero_size", "two_reports"])
def test_ambiguous_or_invalid_entries(tmp_path, issue):
    report, m = fixture_files(tmp_path)
    lines = m.read_text().splitlines()
    if issue == "duplicate":
        lines.append(lines[-1].removeprefix("./"))
    elif issue == "nested":
        lines[-1] = "./other/" + lines[-1][2:]
    elif issue == "missing":
        lines.pop()
    elif issue == "wrong_stem":
        lines[-1] = lines[-1].replace(STEM, GB + "_other")
    elif issue == "bad_md5":
        lines[-1] = lines[-1].replace(DIGEST, "wrong")
    elif issue in ("bad_crc", "changed_crc"):
        fields = lines[1].split("\t")
        fields[2] = "bad" if issue == "bad_crc" else "00000000"
        lines[1] = "\t".join(fields)
    elif issue == "zero_size":
        lines[-1] = lines[-1].rsplit("\t", 1)[0] + "\t0"
    elif issue == "two_reports":
        lines.append(lines[1].replace(STEM, GB + "_other"))
    m.write_text("\n".join(lines) + "\n")
    with pytest.raises(ValueError):
        file_manifest.compare(GB, report, m, "plain", DIGEST)


@pytest.mark.parametrize("digest, size", [("x" * 32, None), ("", None), (DIGEST, 0), (DIGEST, -1)])
def test_bad_depositor_fields(tmp_path, digest, size):
    report, m = fixture_files(tmp_path)
    with pytest.raises(ValueError):
        file_manifest.compare(GB, report, m, "plain", digest, size)
