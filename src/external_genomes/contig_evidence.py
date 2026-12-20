"""Evidence for comparing two authorized, local animal assemblies.

Case and line breaks are ignored. A record is a complete FASTA entry. A block
is a maximal run between gaps, whose length threshold is recorded. Blocks are
a proxy for the assembly's underlying contigs unless a layout confirms them.
"""

import bz2
from collections import Counter, defaultdict, namedtuple
import csv
import gzip
import hashlib
import io
import json
import lzma
import os
from pathlib import Path
import re
from tempfile import NamedTemporaryFile

SCHEMA = 1
ALPHABET = b"ACGTRYSWKMBDHVN"
COMPLEMENT = bytes.maketrans(ALPHABET, b"TGCAYRSWMKVHDBN")
FIELDS = (
    "kind ordinal name start end bp non_n sha256 reverse_sha256 raw_md5 upper_md5 header_sha256"
).split()


def records(stream):
    """Read binary FASTA without splitting each line of chromosome-scale sequences in Python."""
    name, header = b"", b""
    sequence = bytearray()
    fresh_line = True
    while True:
        buf = stream.read(1 << 20)
        if not buf:
            break
        # Complete only a split header. A single unwrapped sequence line can span
        # an entire chromosome and must not be read with an unbounded readline().
        if buf.rfind(b">") > buf.rfind(b"\n"):
            tail = stream.readline(1 << 20)
            if len(tail) == 1 << 20 and not tail.endswith(b"\n"):
                raise ValueError("Excessively long FASTA header")
            buf += tail
        for i, part in enumerate(buf.split(b">")):
            if not i and not part:
                continue  # Preserve line state when a chunk starts with a '>'.
            if i:
                if not fresh_line:
                    raise ValueError("Misplaced FASTA header")
                if header:
                    if not sequence:
                        raise ValueError("Empty FASTA record")
                    yield name, header, sequence
                    sequence = bytearray()
                header, _, part = part.partition(b"\n")
                header = header.strip()
                if not header:
                    raise ValueError("Blank FASTA header")
                name = header.split(None, 1)[0]
                if any(b < 32 or b == 127 for b in name):
                    raise ValueError("Invalid FASTA identifier")
            fresh_line = not part or part.endswith(b"\n")
            letters = part.translate(None, b" \t\r\n")
            if letters and not header:
                raise ValueError("Expected a FASTA header")
            sequence.extend(letters)
    if not header or not sequence:
        raise ValueError("No sequence in FASTA record")
    yield name, header, sequence


def profile_row(kind, number, name, start, seq, raw_md5="", header_hash=""):
    """Coordinates are zero-based and half-open. Use MD5 only to join existing inventories."""
    size = len(seq)
    reverse = seq.translate(COMPLEMENT)
    reverse.reverse()
    return (
        kind,
        number,
        name,
        start,
        start + size,
        size,
        size - seq.count(b"N"),
        hashlib.sha256(seq).hexdigest(),
        hashlib.sha256(reverse).hexdigest(),
        raw_md5,
        hashlib.md5(seq).hexdigest() if raw_md5 else "",
        header_hash,
    )


def fingerprint(stream, target, min_gap=10, window=4096):
    """Write digests, labels and coordinates. No nucleotide strings are saved."""
    if min_gap < 1 or window < 1:
        raise ValueError("Positive gap length and window size required")
    gap = re.compile(b"N{%d,}" % min_gap)
    stats = dict(
        schema=SCHEMA,
        min_gap=min_gap,
        window=window,
        records=0,
        bp=0,
        non_n=0,
        blocks=0,
        windows=0,
        gap_bp=0,
        gaps=0,
        lowercase=0,
    )
    writer = csv.writer(target, delimiter="\t", lineterminator="\n")
    writer.writerow(FIELDS)
    for ordinal, (identifier, header, raw) in enumerate(records(stream), 1):
        name = identifier.decode("utf-8", errors="strict")
        md5 = hashlib.md5(raw).hexdigest()
        seq = raw.upper()
        if seq.translate(None, ALPHABET):
            raise ValueError(f"Non-IUPAC DNA in FASTA record {ordinal}")
        item = profile_row("record", ordinal, name, 0, seq, md5, hashlib.sha256(header).hexdigest())
        writer.writerow(item)
        stats["records"] += 1
        stats["lowercase"] += int(raw != seq)
        stats["bp"] += len(seq)
        stats["non_n"] += item[6]
        # Sample three independent locations, recording the actual coordinates. Avoid low-information windows.
        if len(seq) >= 3 * window:
            for start in (0, (len(seq) - window) // 2, len(seq) - window):
                section = seq[start : start + window]
                if section.count(b"N") <= window // 10:
                    writer.writerow(profile_row("window", ordinal, name, start, section))
                    stats["windows"] += 1
        left = 0
        for match in gap.finditer(seq):
            if left < match.start():
                writer.writerow(profile_row("block", ordinal, name, left, seq[left : match.start()]))
                stats["blocks"] += 1
            stats["gap_bp"] += match.end() - match.start()
            stats["gaps"] += 1
            left = match.end()
        if left < len(seq):
            if not left:
                writer.writerow(("block", *item[1:9], "", "", ""))
            else:
                writer.writerow(profile_row("block", ordinal, name, left, seq[left:]))
            stats["blocks"] += 1
        del seq, raw
    if stats["non_n"] == 0:
        raise ValueError("All sequences consist solely of N")
    target.write("#end\t" + json.dumps(stats, sort_keys=True, separators=(",", ":")) + "\n")
    return stats


def binary_input(handle):
    """Detect gzip, bzip2 and xz streams by magic, including files with no suffix."""
    prefix = handle.peek(6)
    if prefix.startswith(b"\x1f\x8b"):
        return gzip.GzipFile(fileobj=handle)
    if prefix.startswith(b"BZh"):
        return bz2.BZ2File(handle)
    if prefix.startswith(b"\xfd7zXZ\x00"):
        return lzma.LZMAFile(handle)
    return handle


def save_profile(handle, dest, min_gap=10, window=4096, expected_bp=None):
    """Publish a completed profile atomically. Never replace another profile."""
    dest = Path(dest)
    if dest.exists():
        raise FileExistsError(dest)
    with NamedTemporaryFile(dir=dest.parent, prefix=".profile-") as tmp:
        with gzip.GzipFile(filename="", fileobj=tmp, mode="wb", compresslevel=1, mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="") as target:
                stats = fingerprint(binary_input(handle), target, min_gap, window)
                if expected_bp is not None and stats["bp"] != expected_bp:
                    raise ValueError("Unexpected sequence span")
        tmp.flush()
        os.link(tmp.name, dest)
    return stats


Feature = namedtuple("Feature", FIELDS)
Profile = namedtuple("Profile", ("records", "blocks", "windows", "stats"))


def _feature(row):
    if len(row) != len(FIELDS):
        raise ValueError("Bad column count")
    x = Feature(*row[:1], int(row[1]), row[2], *map(int, row[3:7]), *row[7:])
    if (
        x.ordinal < 1
        or not x.name
        or x.start < 0
        or x.end - x.start != x.bp
        or x.bp < 1
        or not 0 <= x.non_n <= x.bp
    ):
        raise ValueError("Invalid sequence coordinates")
    sizes = (64, 64, 32, 32, 64) if x.kind == "record" else (64, 64, 0, 0, 0)
    for n, digest in zip(sizes, x[7:]):
        if len(digest) != n or re.fullmatch("[0-9a-f]*", digest) is None:
            raise ValueError("Invalid digest")
    return x


def read_profile(path):
    """Reject partial or inconsistent profile files, including missing records, blocks or footer."""
    recs, blocks, windows = [], [], []
    footer = None
    with gzip.open(path, "rt", encoding="utf-8", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t", strict=True)
        if next(rows, None) != FIELDS:
            raise ValueError("Unknown profile format")
        for row in rows:
            if footer is not None:
                raise ValueError("Unexpected data after footer")
            if row[:1] == ["#end"] and len(row) == 2:
                footer = json.loads(row[1])
                continue
            x = _feature(row)
            if x.kind == "record":
                if x.ordinal != len(recs) + 1 or x.start:
                    raise ValueError("Unexpected record index")
                recs.append(x)
            else:
                if x.ordinal != len(recs) or x.name != recs[-1].name or x.end > recs[-1].bp:
                    raise ValueError("Feature outside parent record")
                if x.kind == "block":
                    blocks.append(x)
                elif x.kind == "window":
                    windows.append(x)
                else:
                    raise ValueError("Unknown profile row")
    if not isinstance(footer, dict) or footer.get("schema") != SCHEMA:
        raise ValueError("Missing or incompatible footer")
    if any(
        type(footer.get(k)) is not int or footer[k] < 1 for k in ("min_gap", "window", "records", "non_n")
    ):
        raise ValueError("Invalid profile parameters")
    if type(footer.get("lowercase")) is not int or not 0 <= footer["lowercase"] <= len(recs):
        raise ValueError("Invalid lowercase count")
    w = footer["window"]
    previous = (0, 0)
    for x in windows:
        size = recs[x.ordinal - 1].bp
        if (
            x.bp != w
            or size < 3 * w
            or x.start not in (0, (size - w) // 2, size - w)
            or w - x.non_n > w // 10
            or (x.ordinal, x.start) <= previous
        ):
            raise ValueError("Unexpected sampling window")
        previous = (x.ordinal, x.start)
    counts = dict(
        records=len(recs),
        blocks=len(blocks),
        windows=len(windows),
        gaps=0,
        gap_bp=0,
        non_n=sum(x.non_n for x in recs),
        bp=sum(x.bp for x in recs),
    )
    i = 0
    for rec in recs:
        end = non_n = 0
        while i < len(blocks) and blocks[i].ordinal == rec.ordinal:
            block = blocks[i]
            if block.start < end or (block.start == end and end):
                raise ValueError("Blocks out of order or overlapping")
            if block.start > end:
                if block.start - end < footer["min_gap"]:
                    raise ValueError("Short gap")
                counts["gaps"] += 1
                counts["gap_bp"] += block.start - end
            if block.bp == rec.bp and (block.sha256, block.reverse_sha256) != (
                rec.sha256,
                rec.reverse_sha256,
            ):
                raise ValueError("Full block digest disagrees with parent")
            non_n += block.non_n
            end = block.end
            i += 1
        if non_n != rec.non_n:
            raise ValueError("Missing or inconsistent blocks")
        if end < rec.bp:
            if rec.bp - end < footer["min_gap"]:
                raise ValueError("Short terminal gap")
            counts["gaps"] += 1
            counts["gap_bp"] += rec.bp - end
    if any(type(footer.get(k)) is not int or footer[k] != v for k, v in counts.items()):
        raise ValueError("Footer totals disagree")
    return Profile(recs, blocks, windows, footer)


def _key(x):
    # Comparing both digests also checks strand bookkeeping, including palindromes.
    return (x.bp, x.non_n, min(x.sha256, x.reverse_sha256), max(x.sha256, x.reverse_sha256))


def _block_paths(profile):
    """Keep block order and relative orientations, allowing whole-scaffold reversal."""
    paths = Counter()
    i = 0
    for rec in profile.records:
        path = []
        while i < len(profile.blocks) and profile.blocks[i].ordinal == rec.ordinal:
            x = profile.blocks[i]
            path.append((x.sha256, x.reverse_sha256))
            i += 1
        if path:
            paths[min(tuple(f for f, r in path), tuple(r for f, r in reversed(path)))] += 1
    return paths


MEMBERS = (
    "kind status left_ordinal left_name left_start left_end right_ordinal right_name "
    "right_start right_end left_copies right_copies"
).split()


def _coordinates(x):
    return (x.ordinal, x.name, x.start, x.end) if x else ("", "", "", "")


def _inventory(left, right, writer):
    """Multiset intersection. Repeated sequences contribute at most min(left, right) copies."""
    keys_left = Counter(_key(x) for x in left)
    keys_right = Counter(_key(x) for x in right)
    slots = defaultdict(list)
    for j in reversed(range(len(right))):
        x = right[j]
        slots[(_key(x), x.sha256)].append(j)
    used = set()
    counts = dict(
        left=len(left),
        right=len(right),
        left_bp=sum(x.bp for x in left),
        right_bp=sum(x.bp for x in right),
        matched=0,
        matched_bp=0,
        matched_non_n=0,
        forward=0,
        reverse=0,
        ambiguous_copies=0,
    )

    def report(a, b, status):
        if writer is not None:
            key = _key(a or b)
            writer.writerow(
                (
                    (a or b).kind,
                    status,
                    *_coordinates(a),
                    *_coordinates(b),
                    keys_left[key],
                    keys_right[key],
                )
            )

    unmatched = []
    for status in ("forward", "reverse"):
        for x in left if status == "forward" else unmatched:
            key = _key(x)
            available = slots.get((key, x.sha256 if status == "forward" else x.reverse_sha256))
            if not available:
                if status == "forward":
                    unmatched.append(x)
                else:
                    report(x, None, "left_only")
                continue
            j = available.pop()
            used.add(j)
            counts[status] += 1
            counts["matched"] += 1
            counts["matched_bp"] += x.bp
            counts["matched_non_n"] += x.non_n
            counts["ambiguous_copies"] += int(keys_left[key] > 1 or keys_right[key] > 1)
            report(x, right[j], status)
    if writer is not None:
        for j, y in enumerate(right):
            if j not in used:
                report(None, y, "right_only")
    counts["complete"] = counts["matched"] == len(left) == len(right)
    return counts


def _by_name(left, right):
    """Independent comparison at the same labels and coordinates, without forcing any pairing."""

    def unique(p):
        freq = Counter(x.name for x in p.records)
        return {x.name: x for x in p.records if freq[x.name] == 1}

    a, b = unique(left), unique(right)
    names = a.keys() & b.keys()
    shared = dict(unique_common=len(names), forward=0, reverse=0, different=0, identical_headers=0)
    for name in names:
        x, y = a[name], b[name]
        shared["identical_headers"] += int(x.header_sha256 == y.header_sha256)
        if x.sha256 == y.sha256:
            shared["forward"] += 1
        elif x.sha256 == y.reverse_sha256:
            shared["reverse"] += 1
        else:
            shared["different"] += 1
    positions = {(w.name, w.start, w.end): w for w in right.windows if w.name in names}
    shared["windows_tested"] = shared["windows_equal"] = 0
    for w in left.windows:
        q = positions.get((w.name, w.start, w.end))
        if q:
            shared["windows_tested"] += 1
            shared["windows_equal"] += int(q.sha256 == w.sha256)
    return shared


def compare(left, right, members=None):
    """Describe content evidence without inferring accessions, taxonomic identity or novelty."""
    if any(left.stats[k] != right.stats[k] for k in ("min_gap", "window")):
        raise ValueError("Use the same profiling parameters on both assemblies")
    writer = csv.writer(members, delimiter="\t", lineterminator="\n") if members is not None else None
    if writer:
        writer.writerow(MEMBERS)
    whole = _inventory(left.records, right.records, writer)
    pieces = _inventory(left.blocks, right.blocks, writer)
    windows = _inventory(left.windows, right.windows, writer)
    if whole["complete"]:
        status = "same_sequences" if not whole["reverse"] else "same_sequences_up_to_strand"
    elif pieces["complete"]:
        status = (
            "same_blocks_different_gaps"
            if _block_paths(left) == _block_paths(right)
            else "same_blocks_different_paths"
        )
    elif pieces["matched_non_n"] or whole["matched_non_n"]:
        status = "partial"
    else:
        status = "no_exact_sequence_or_block_match"
    return dict(
        result=status,
        left=left.stats,
        right=right.stats,
        records=whole,
        blocks=pieces,
        windows=windows,
        labels=_by_name(left, right),
    )


def select_record(handle, ordinal):
    """Use the record number to disambiguate duplicate FASTA identifiers."""
    if ordinal < 1:
        raise ValueError("Record numbers start at one")
    for i, (name, _, raw) in enumerate(records(binary_input(handle)), 1):
        if i == ordinal:
            seq = raw.upper()
            if seq.translate(None, ALPHABET):
                raise ValueError("Non-IUPAC DNA")
            return name.decode("utf-8"), seq
    raise ValueError(f"Record {ordinal} missing")


def _common_end(a, b, limit):
    n = 0
    while n + 65536 <= limit and a[n : n + 65536] == b[n : n + 65536]:
        n += 65536
    while n < limit and a[n] == b[n]:
        n += 1
    return n


def differences(left, right, reverse=False, limit=30):
    """Exact matching flanks, then coordinate disagreements on equal-length pairs only."""
    if limit < 1:
        raise ValueError("Positive interval limit required")
    aname, a = left
    bname, b = right
    if reverse:
        b = b.translate(COMPLEMENT)[::-1]
    short = min(len(a), len(b))
    prefix = _common_end(a, b, short)
    suffix = _common_end(memoryview(a)[::-1], memoryview(b)[::-1], short - prefix)
    result = dict(
        left_name=aname,
        right_name=bname,
        left_bp=len(a),
        right_bp=len(b),
        reverse=reverse,
        prefix=prefix,
        suffix=suffix,
        left_span=[prefix, len(a) - suffix],
        right_oriented_span=[prefix, len(b) - suffix],
    )
    if len(a) != len(b):
        result["result"] = "length_difference"
        return result
    runs = []
    count = total = 0
    start = None
    end = len(a) - suffix
    for i in range(prefix, end, 65536):
        stop = min(i + 65536, end)
        if start is None and a[i:stop] == b[i:stop]:
            continue
        for j in range(i, stop):
            if a[j] != b[j]:
                total += 1
                if start is None:
                    start = j
                    count += 1
            elif start is not None:
                if len(runs) < limit:
                    runs.append([start, j])
                start = None
    if start is not None and len(runs) < limit:
        runs.append([start, end])
    result.update(
        result="same_sequence" if not total else "coordinate_differences",
        unequal_bp=total,
        run_count=count,
        first_intervals=runs,
    )
    return result
