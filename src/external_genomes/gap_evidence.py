"""Compare gap positions in a source profile and an NCBI genomic gaps table."""

from collections import Counter, defaultdict
import csv

from .assembly_inventory import _select_scope, _text

HEADER = ["# accession.version", "start", "stop", "gap_length", "gap_type", "linkage_evidence"]


def _read(path, entries):
    """Convert inclusive one-based intervals to half-open offsets on the exact version."""
    sizes = {r.sequence_id: r.bp for r in entries}
    runs = defaultdict(list)
    with _text(path) as stream:
        if stream.readline().rstrip("\r\n").split("\t") != HEADER:
            raise ValueError("Unexpected NCBI genomic gaps header")
        for line in stream:
            fields = line.rstrip("\r\n").split("\t")
            if (
                len(fields) != len(HEADER)
                or not line.endswith("\n")
                or not all(x.isdecimal() for x in fields[1:4])
                or fields[0] not in sizes
            ):
                raise ValueError("Truncated gap or accession outside the versioned report")
            seq = fields[0]
            start, end, length = map(int, fields[1:4])
            if not 1 <= start <= end <= sizes[seq] or end - start + 1 != length:
                raise ValueError("Invalid gap interval or length")
            runs[seq].append((start - 1, end))
    if not runs:
        raise ValueError("No interval binds this gap table to the report")
    return runs


def _complement(intervals, bp):
    """Return the intervals between blocks, or the blocks between gaps."""
    end = 0
    for a, b in intervals:
        if a < end:
            raise ValueError("Overlapping or repeated intervals")
        if a > end:
            yield end, a
        end = b
    if end < bp:
        yield end, bp


def _normalize(runs, bp, threshold):
    # Merge adjacent annotated gaps before filtering to match continuous runs of Ns.
    blocks = _complement(sorted(runs), bp)
    return tuple((a, b) for a, b in _complement(blocks, bp) if b - a >= threshold)


def compare(profile, entries, gaps, scope="all", members=None):
    """Match records by span and ordered gap coordinates, independent of names and order."""
    runs = _read(gaps, entries)
    selected = _select_scope(entries, scope)
    if not selected:
        raise ValueError("Empty comparison scope")
    minimum = profile.stats["min_gap"]
    normalized = {
        e.sequence_id: _normalize(runs[e.sequence_id], e.bp, minimum)
        for e in entries
        if e.sequence_id in runs
    }
    targets, blocks = defaultdict(list), Counter()
    paths, source_paths, trimmed = Counter(), Counter(), Counter()
    stripped = 0
    for entry in reversed(selected):
        intervals = normalized.get(entry.sequence_id, ())
        targets[entry.bp, intervals].append(entry.sequence_id)
        path = tuple(b - a for a, b in _complement(intervals, entry.bp))
        paths[path] += 1
        blocks.update(path)
    copies = {k: len(v) for k, v in targets.items()}
    local = defaultdict(list)
    for x in profile.blocks:
        local[x.ordinal].append((x.start, x.end))
    writer = csv.writer(members, delimiter="\t", lineterminator="\n") if members is not None else None
    if writer:
        writer.writerow(["status", "ordinal", "source", "archive", "bp", "gaps", "archive_copies"])
    matched = matched_bp = matched_gaps = ambiguous = 0
    for r in profile.records:
        intervals = tuple(_complement(local[r.ordinal], r.bp))
        key = r.bp, intervals
        source_paths[tuple(b - a for a, b in local[r.ordinal])] += 1
        if local[r.ordinal]:
            offset, end = local[r.ordinal][0][0], local[r.ordinal][-1][1]
            interior = tuple((a - offset, b - offset) for a, b in intervals if a and b < r.bp)
            trimmed[end - offset, interior] += 1
            stripped += offset + r.bp - end
        seq = ""
        if targets.get(key):
            seq = targets[key].pop()
            matched += 1
            matched_bp += r.bp
            matched_gaps += len(intervals)
            ambiguous += int(copies[key] > 1)
        if writer:
            writer.writerow(
                [
                    "layout" if seq else "source_only",
                    r.ordinal,
                    r.name,
                    seq,
                    r.bp,
                    len(intervals),
                    copies.get(key, 0),
                ]
            )
    if writer:
        for (bp, intervals), pending in targets.items():
            for seq in reversed(pending):
                writer.writerow(["archive_only", "", "", seq, bp, len(intervals), copies[bp, intervals]])
    source_blocks = Counter(x.bp for x in profile.blocks)
    shared = source_blocks & blocks
    return dict(
        scope=scope,
        min_gap=minimum,
        source_records=len(profile.records),
        archive_records=len(selected),
        archive_excluded=len(entries) - len(selected),
        source_bp=profile.stats["bp"],
        archive_bp=sum(e.bp for e in selected),
        source_gap_runs=profile.stats["gaps"],
        archive_gap_runs=sum(len(normalized.get(e.sequence_id, ())) for e in selected),
        records_same_layout=matched,
        bp_same_layout=matched_bp,
        gaps_on_matching_records=matched_gaps,
        ambiguous_archive_copies=ambiguous,
        all_layouts_agree=matched == len(profile.records) == len(selected),
        ordered_block_length_matches=sum((paths & source_paths).values()),
        terminal_gap_bp=stripped,
        records_matching_after_terminal_trim=sum((trimmed & Counter(copies)).values()),
        source_blocks=len(profile.blocks),
        archive_blocks=sum(blocks.values()),
        shared_block_lengths=sum(shared.values()),
        shared_block_bp=sum(n * bp for bp, n in shared.items()),
    )
