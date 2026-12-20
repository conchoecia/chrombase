"""Compare a depositor's file checksum to a versioned NCBI genomic FASTA manifest."""

import gzip
import hashlib
from pathlib import Path
import re
import zlib

from .assembly_inventory import assembly_report


FORMS = {"plain": "uncompressed_checksums.txt", "gzip": "md5checksums.txt"}
HEADER = "#file\tmd5sum\tcrc32\tsize"


def _md5(value):
    if not re.fullmatch(r"[0-9a-fA-F]{32}", value):
        raise ValueError("Expected a 32-digit hexadecimal MD5")
    return value.lower()


def _entries(path, form):
    """Read only top-level rows. Nested directories can contain other assemblies."""
    plain = form == "plain"
    with Path(path).open(encoding="utf-8-sig") as f:
        if plain and next(f, "").rstrip("\r\n") != HEADER:
            raise ValueError(f"Expected the header of {FORMS[form]}")
        for line in f:
            line = line.rstrip("\r\n")
            if not line:
                continue
            if plain:
                fields = line.split("\t")
                if len(fields) != 4:
                    raise ValueError("Invalid uncompressed checksum row")
                name, digest, crc, count = fields
                if not re.fullmatch("[0-9a-fA-F]{8}", crc) or not count.isdecimal():
                    raise ValueError("Invalid CRC32 or byte count")
                size = int(count)
                crc = crc.lower()
            else:
                match = re.fullmatch(r"([a-fA-F0-9]{32}) [ *](.+)", line)
                if not match:
                    raise ValueError("Invalid md5checksums.txt row")
                digest, name = match.groups()
                size = crc = None
            name = name.removeprefix("./")
            if "/" not in name:
                yield name, (_md5(digest), size, crc)


def _report_stats(path):
    opener = gzip.open if Path(path).suffix == ".gz" else open
    h = hashlib.md5()
    total = crc = 0
    with opener(path, "rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
            total += len(chunk)
            crc = zlib.crc32(chunk, crc)
    return h.hexdigest(), total, f"{crc:08x}"


def compare(accession, report, manifest, form, source_md5, source_bytes=None):
    """Check the exact file representation. This does not infer sequence identity."""
    if form not in FORMS:
        raise ValueError("Choose plain or gzip")
    source_md5 = _md5(source_md5)
    if source_bytes is not None and source_bytes <= 0:
        raise ValueError("Expected a positive source file size")
    assembly_report(report, accession)
    entries = {}
    for name, stats in _entries(manifest, form):
        if name in entries:
            raise ValueError(f"Duplicate manifest entry for {name}")
        entries[name] = stats

    suffix = "_assembly_report.txt"
    reports = [
        name for name in entries
        if name.startswith(accession + "_") and name.endswith(suffix)
    ]
    if len(reports) != 1:
        raise ValueError("Expected one assembly report for the requested accession version")
    name = reports[0]
    report_md5, size, crc = _report_stats(report)
    expected = (report_md5, size, crc) if form == "plain" else (report_md5, None, None)
    if entries[name] != expected:
        raise ValueError("Assembly report does not match the manifest")

    target = name.removesuffix(suffix) + "_genomic.fna" + (".gz" if form == "gzip" else "")
    if target not in entries:
        raise ValueError("Missing whole-genome FASTA for the verified assembly report")
    digest, archive_bytes, _ = entries[target]
    if archive_bytes == 0:
        raise ValueError("Empty genomic FASTA")
    size_match = None
    if archive_bytes is not None and source_bytes is not None:
        size_match = archive_bytes == source_bytes
    state = "different_md5"
    if source_md5 == digest:
        state = "size_conflict" if size_match is False else "matching_md5"
    return dict(
        accession=accession,
        representation=form,
        report_md5=report_md5,
        archive_file=target,
        archive_md5=digest,
        archive_bytes=archive_bytes,
        source_md5=source_md5,
        source_bytes=source_bytes,
        size_match=size_match,
        result=state,
    )
