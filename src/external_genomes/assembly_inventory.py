"""Join NCBI assembly reports to ENA sequence metadata and local assembly profiles."""

from collections import Counter, defaultdict, namedtuple
import csv
import gzip
from pathlib import Path
import re

Sequence = namedtuple("Sequence", "name role location sequence_id bp genbank unit", defaults=("",))
COLUMNS = (
    "Sequence-Name",
    "Sequence-Role",
    "Assigned-Molecule",
    "Assigned-Molecule-Location/Type",
    "GenBank-Accn",
    "Relationship",
    "RefSeq-Accn",
    "Assembly-Unit",
    "Sequence-Length",
)
ENA = ("assembly_accession", "sequence_accession", "base_count", "sequence_md5")


def _text(path):
    opener = gzip.open if Path(path).suffix == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def assembly_report(path, accession):
    """Select the requested side of a paired report. RefSeq can differ from GenBank."""
    if re.fullmatch(r"GC[AF]_\d{9}\.\d+", accession) is None:
        raise ValueError("Expected a versioned assembly accession")
    is_genbank = accession.startswith("GCA_")
    entries = []
    headers = {}
    seen = set()
    schema = False
    with _text(path) as f:
        for line in f:
            if line.startswith("#"):
                m = re.match(
                    r"# (GenBank|RefSeq) assembly accession:\s*(GC[AF]_\d{9}\.\d+)\b", line
                )
                if m:
                    if m[1] in headers:
                        raise ValueError("Repeated assembly accession declaration")
                    headers[m[1]] = m[2]
                if line.startswith("# Sequence-Name\t"):
                    if schema or tuple(line[2:].rstrip("\r\n").split("\t")[:9]) != COLUMNS:
                        raise ValueError("Unexpected assembly report columns")
                    schema = True
                continue
            if not line.strip():
                continue
            if not schema or not line.endswith(("\n", "\r")):
                raise ValueError("Missing report header or truncated record")
            row = line.rstrip("\r\n").split("\t")
            if len(row) < 9 or not row[8].isdigit() or int(row[8]) < 1:
                raise ValueError("Invalid sequence report row")
            seq = row[4 if is_genbank else 6]
            if seq == "na":
                continue
            if not re.fullmatch(r"[A-Za-z0-9_]+\.\d+", seq) or seq in seen:
                raise ValueError("Invalid or duplicate sequence accession")
            seen.add(seq)
            gb = row[4] if (is_genbank or row[5] == "=") and row[4] != "na" else ""
            entries.append(Sequence(row[0], row[1], row[3], seq, int(row[8]), gb, row[7]))
    if headers.get("GenBank" if is_genbank else "RefSeq") != accession or not entries:
        raise ValueError("Requested assembly version absent from report")
    return headers.get("GenBank", ""), entries


def ena_checksums(path, genbank, entries):
    """Use only exact sequence.version and length matches within the specified GenBank lineage."""
    lengths = {r.genbank: r.bp for r in entries if r.genbank}
    result = {}
    with _text(path) as handle:
        table = csv.DictReader(handle, delimiter="\t")
        if not table.fieldnames or not set(ENA).issubset(table.fieldnames):
            raise ValueError("Missing ENA sequence metadata columns")
        for row in table:
            key = row["sequence_accession"]
            if (
                not genbank
                or row["assembly_accession"] not in (genbank, genbank.split(".")[0])
                or key not in lengths
            ):
                continue
            if row["base_count"] != str(lengths[key]):
                raise ValueError(f"Conflicting span for {key}")
            digest = (row["sequence_md5"] or "").lower()
            if not digest:
                continue
            if re.fullmatch("[0-9a-f]{32}", digest) is None or result.setdefault(key, digest) != digest:
                raise ValueError(f"Invalid or conflicting sequence MD5 for {key}")
    return result


def _length_summary(records, entries):
    local = Counter(x.bp for x in records)
    archive = Counter(r.bp for r in entries)
    common = local & archive
    labels = Counter((x.name, x.bp) for x in records)
    shared = labels & Counter((r.name, r.bp) for r in entries)
    ids = labels & Counter((r.sequence_id, r.bp) for r in entries)
    return dict(
        local_records=len(records),
        local_bp=sum(r.bp for r in records),
        archive_records=len(entries),
        archive_bp=sum(x.bp for x in entries),
        equal_length_records=sum(common.values()),
        equal_length_bp=sum(k * v for k, v in common.items()),
        same_length_inventory=local == archive,
        matched_name_length=sum(shared.values()),
        matched_accession_length=sum(ids.values()),
    )


IndexEntry = namedtuple("IndexEntry", "name bp")


def read_index(path):
    """Read five-column FASTA indexes, including indexes of bgzip FASTA files."""
    rows = []
    seen = set()
    end = 0
    with _text(path) as f:
        for i, line in enumerate(f, 1):
            fields = line.rstrip("\r\n").split("\t")
            if (
                not line.endswith(("\r", "\n"))
                or len(fields) != 5
                or not fields[0]
                or not fields[0].isprintable()
                or any(c.isspace() for c in fields[0])
                or not all(v.isascii() and v.isdecimal() for v in fields[1:])
            ):
                raise ValueError(f"Invalid FASTA index row {i}")
            name = fields[0]
            bp, offset, bases, width = map(int, fields[1:])
            if name in seen:
                raise ValueError(f"Duplicate FASTA index name at row {i}")
            if (
                bp < 1
                or not 1 <= bases <= bp
                or width - bases not in (0, 1, 2)
                or (width == bases and bp > bases)
                or offset < end + len(name.encode("utf-8")) + 2
            ):
                raise ValueError(f"Inconsistent FASTA index coordinates at row {i}")
            # Offsets refer to the uncompressed byte stream. Allow comments,
            # CRLF and a missing final newline, but reject overlapping rows.
            end = offset + bp + (bp - 1) // bases * (width - bases)
            rows.append(IndexEntry(name, bp))
            seen.add(name)
    if not rows:
        raise ValueError("Empty FASTA index")
    return rows


def compare_index(records, entries, scope="all", members=None):
    """Measure a named inventory without inferring base identity from lengths."""
    if scope == "all":
        selected = entries
    elif scope == "nuclear":
        organelles = {"Mitochondrion", "Plastid", "Chloroplast"}
        selected = [r for r in entries if r.location not in organelles and r.unit != "non-nuclear"]
    elif scope == "primary":
        selected = [r for r in entries if r.unit == "Primary Assembly"]
    elif scope == "placed":
        selected = [
            r for r in entries if r.role == "assembled-molecule" and r.location == "Chromosome"
        ]
    else:
        raise ValueError("Unknown assembly scope")
    if not records or not selected:
        raise ValueError("Empty index or archive scope")
    local = Counter(r.bp for r in records)
    archive = Counter(r.bp for r in selected)
    single = {n for n in local if local[n] == archive[n] == 1}
    if members is not None:
        # A length with multiple copies has no unique pairing. Retain both
        # lists in full, with counts, so no arbitrary assignment is implied.
        writer = csv.writer(members, delimiter="\t", lineterminator="\n")
        writer.writerow(
            ("side", "name", "sequence_id", "bp", "index_copies", "archive_copies", "unique_length")
        )
        for side, items in (("index", records), ("archive", selected)):
            for r in items:
                writer.writerow(
                    (
                        side,
                        r.name,
                        getattr(r, "sequence_id", ""),
                        r.bp,
                        local[r.bp],
                        archive[r.bp],
                        int(r.bp in single),
                    )
                )
    return dict(
        scope=scope,
        archive_excluded_records=len(entries) - len(selected),
        archive_excluded_bp=sum(r.bp for r in entries) - sum(r.bp for r in selected),
        unique_shared_lengths=len(single),
        sequence_comparison="untested",
        **_length_summary(records, selected),
    )


def compare_inventory(profile, entries, checksums, members=None):
    """Compare sequence inventories and independently account for available checksums.

    Archive MD5s refer to uppercase forward strands. A missing digest is untested.
    Repeated content is consumed once per occurrence, independently of labels.
    """
    if not entries:
        raise ValueError("Empty reference inventory")
    slots = defaultdict(list)
    for x in reversed(profile.records):
        slots[(x.bp, x.upper_md5)].append(x)
    writer = None
    if members is not None:
        writer = csv.writer(members, delimiter="\t", lineterminator="\n")
        writer.writerow(
            (
                "archive_record",
                "name",
                "role",
                "location",
                "bp",
                "checksum_status",
                "local_ordinal",
                "local_name",
                "local_copies",
            )
        )
    copies = {k: len(v) for k, v in slots.items()}
    matched = covered = matched_bp = covered_bp = 0
    for r in entries:
        digest = checksums.get(r.genbank) if r.genbank else None
        x = None
        status = "unavailable"
        if digest:
            covered += 1
            covered_bp += r.bp
            pool = slots.get((r.bp, digest))
            if pool:
                x = pool.pop()
                matched += 1
                matched_bp += r.bp
                status = "matched"
            else:
                status = "no_forward_copy"
        if writer:
            writer.writerow(
                (
                    r.sequence_id,
                    r.name,
                    r.role,
                    r.location,
                    r.bp,
                    status,
                    x.ordinal if x else "",
                    x.name if x else "",
                    copies.get((r.bp, digest), 0) if digest else "",
                )
            )
    return dict(
        **_length_summary(profile.records, entries),
        available_md5=covered,
        available_md5_bp=covered_bp,
        unmatched_md5=covered - matched,
        matched_md5=matched,
        matched_md5_bp=matched_bp,
        full_forward_md5_match=matched == len(entries) == len(profile.records),
    )
