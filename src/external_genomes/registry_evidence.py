"""Check a local FASTA against Refgenie v4 metadata and a versioned NCBI report."""

from base64 import urlsafe_b64encode
from collections import defaultdict, deque
import csv
import hashlib
import json
import re

from . import assembly_inventory as inv
from . import contig_evidence as ev


def _digest(seq):
    return urlsafe_b64encode(hashlib.sha512(seq).digest()[:24]).decode("ascii")


def _metadata(path, digest, entries):
    """Use literal, versioned accessions only. Alias and label matches are insufficient."""
    if not re.fullmatch(r"[A-Za-z0-9_-]{32}", digest):
        raise ValueError("Invalid collection digest")
    with inv._text(path) as src:
        data = json.load(src)
    if not isinstance(data, dict) or data.get("digest") != digest:
        raise ValueError("Unexpected registry collection")
    seqs = data.get("sequences")
    if not isinstance(seqs, list) or not seqs or len(seqs) != data.get("n_sequences"):
        raise ValueError("Incomplete registry inventory")
    lengths = {r.sequence_id: r.bp for r in entries}
    results = {}
    size = 0
    for row in seqs:
        if not isinstance(row, dict):
            raise ValueError("Invalid sequence metadata")
        name = row.get("name")
        bp = row.get("length")
        if not isinstance(name, str) or not name or type(bp) is not int or bp <= 0:
            raise ValueError("Invalid registry name or length")
        size += bp
        if name not in lengths:
            continue
        if name in results or lengths[name] != bp:
            raise ValueError(f"Repeated identifier or conflicting length for {name}")
        sha = row.get("sha512t24u")
        md5 = row.get("md5")
        if sha is not None and (not isinstance(sha, str) or not re.fullmatch(r"[a-zA-Z0-9_-]{32}", sha)):
            raise ValueError("Invalid reference sequence digest")
        if md5 is not None and (not isinstance(md5, str) or not re.fullmatch(r"[0-9a-f]{32}", md5)):
            raise ValueError("Invalid reference MD5")
        results[name] = (sha, md5)
    if size != data.get("total_length"):
        raise ValueError("Inconsistent registry base count")
    if not results:
        raise ValueError("No versioned sequence accessions in common")
    return results, len(seqs), size


def compare(fasta, accession, report, path, digest, members=None):
    """Use forward, uppercase sha512t24u. Require agreement with MD5 when supplied."""
    _, entries = inv.assembly_report(report, accession)
    refs, count, bp = _metadata(path, digest, entries)
    seen = defaultdict(deque)
    bases = informative = 0
    for ordinal, (name, _, raw) in enumerate(ev.records(ev.binary_input(fasta)), 1):
        seq = raw.upper()
        if seq.translate(None, ev.ALPHABET):
            raise ValueError(f"Non-IUPAC DNA in FASTA record {ordinal}")
        bases += len(seq)
        informative += len(seq) - seq.count(b"N")
        key = len(seq), _digest(seq)
        seen[key].append(
            (ordinal, name.decode("utf-8", "backslashreplace"), hashlib.md5(seq).hexdigest())
        )
        del raw, seq
    if not informative:
        raise ValueError("No usable sequence")
    writer = csv.writer(members, delimiter="\t", lineterminator="\n") if members is not None else None
    if writer:
        writer.writerow(
            "sequence_id archive_name role location bp status local_ordinal local_name available_copies".split()
        )
    tested = matched = matched_bp = both = 0
    for r in entries:
        sha, md5 = refs.get(r.sequence_id, (None, None))
        status = "missing_digest"
        index = name = copies = ""
        if sha:
            tested += 1
            choices = seen.get((r.bp, sha))
            status = "unmatched"
            if choices:
                copies = len(choices)
                index, name, checksum = choices.popleft()
                if md5 is not None and md5 != checksum:
                    raise ValueError(f"Conflicting reference checksums for {r.sequence_id}")
                matched += 1
                matched_bp += r.bp
                both += int(md5 is not None)
                status = "matched"
        if writer:
            writer.writerow(
                (r.sequence_id, r.name, r.role, r.location, r.bp, status, index, name, copies)
            )
    return dict(
        accession=accession,
        collection=digest,
        registry_records=count,
        registry_bp=bp,
        bound_identifiers=len(refs),
        local_records=ordinal,
        local_bp=bases,
        archive_records=len(entries),
        archive_bp=sum(r.bp for r in entries),
        available_sha512t24u=tested,
        matched_sha512t24u=matched,
        matched_both=both,
        matched_bp=matched_bp,
        unmatched_local=ordinal - matched,
        unmatched_archive=len(entries) - matched,
        full_forward_match=matched == ordinal == len(entries),
    )
