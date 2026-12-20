"""Trace exact chromosome segments to local draft sequences without an alignment service."""

from collections import Counter, defaultdict
import csv
import hashlib
import re

from .contig_evidence import ALPHABET, COMPLEMENT, binary_input, records


def _dna(handle):
    for label, _, raw in records(binary_input(handle)):
        dna = raw.upper()
        if dna.translate(None, ALPHABET):
            raise ValueError("Expected IUPAC genomic DNA")
        yield label.decode("utf-8"), dna


def _key(seq):
    return len(seq), hashlib.sha256(seq).digest()


def _lookup(block, draft, index, minimum, budget):
    """Prefer matches to whole records, then search both strands for contained segments."""
    rev = block.translate(COMPLEMENT)[::-1]
    strands = [(block, "?")] if rev == block else [(block, "+"), (rev, "-")]
    hit = None
    for part, strand in strands:
        for i in index.get(_key(part), ()):
            if draft[i][1] == part:
                if hit is not None:
                    return "multiple_whole", None, 0
                hit = (i, 0, len(part), strand)
    if hit is not None:
        return "whole", hit, 0
    if len(block) < minimum:
        return "below_minimum", None, 0
    work = 0
    for i, (_, dna) in enumerate(draft):
        if len(dna) <= len(block):
            continue
        for part, strand in strands:
            if work + len(dna) > budget:
                return "search_limit", None, work
            work += len(dna)
            pos = dna.find(part)
            if pos >= 0:
                if hit is not None or dna.find(part, pos + 1) >= 0:
                    return "multiple_segments", None, work
                hit = (i, pos, pos + len(part), strand)
    return ("segment" if hit else "absent"), hit, work


def trace(source, assembly, members=None, min_gap=10, min_segment=1000, search_bp=100_000_000_000):
    """Retain the draft in memory. Cap bases searched for fragments across both strands.

    A whole-record hit is preferred even when that sequence is contained elsewhere.
    Overlapping source intervals remain visible in the accounting.
    """
    if min_gap < 1 or min_segment < 1 or search_bp < 0:
        raise ValueError("Expected positive gap and segment lengths and a nonnegative budget")
    draft = list(_dna(source))
    index = defaultdict(list)
    for i, (_, seq) in enumerate(draft):
        index[_key(seq)].append(i)
    gap = re.compile(b"N{%d,}" % min_gap)
    placed = defaultdict(list)
    counts = Counter()
    writer = None
    if members is not None:
        writer = csv.writer(members, delimiter="\t", lineterminator="\n")
        writer.writerow(
            "assembly_ordinal assembly_name start end status draft_ordinal draft_name draft_start draft_end strand".split()
        )
    matched = total = scanned = assembly_bp = 0
    for ordinal, (label, seq) in enumerate(_dna(assembly), 1):
        assembly_bp += len(seq)
        start = 0
        for stop, next_start in _boundaries(seq, gap):
            if stop > start:
                part = seq[start:stop]
                total += len(part)
                status, hit, work = _lookup(part, draft, index, min_segment, search_bp - scanned)
                counts[status] += 1
                scanned += work
                location = ("", "", "", "", "")
                if hit is not None:
                    i, begin, end, strand = hit
                    placed[i].append((begin, end))
                    matched += len(part)
                    location = (i + 1, draft[i][0], begin, end, strand)
                if writer:
                    writer.writerow((ordinal, label, start, stop, status, *location))
            start = next_start
    if not total or not any(n.count(b"N") < len(n) for _, n in draft):
        raise ValueError("No usable sequence")
    covered = 0
    for regions in placed.values():
        end = 0
        for left, right in sorted(regions):
            covered += max(0, right - max(left, end))
            end = max(end, right)
    draft_bp = sum(len(seq) for _, seq in draft)
    return dict(
        draft_records=len(draft),
        draft_bp=draft_bp,
        assembly_records=ordinal,
        assembly_bp=assembly_bp,
        min_gap=min_gap,
        min_segment=min_segment,
        search_budget=search_bp,
        searched_bp=scanned,
        blocks=dict(counts),
        block_bp=total,
        matched_bp=matched,
        unresolved_bp=total - matched,
        gap_bp=assembly_bp - total,
        source_records_used=len(placed),
        source_bp_used=covered,
        repeated_source_bp=matched - covered,
        unused_source_bp=draft_bp - covered,
    )


def _boundaries(seq, gap):
    for m in gap.finditer(seq):
        yield m.start(), m.end()
    yield len(seq), len(seq)
