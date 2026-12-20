"""Check whether a saved assembly profile contains complete scaffold components."""

import csv
from collections import Counter, defaultdict

FIELDS = [
    "assembly_ordinal",
    "assembly_name",
    "start",
    "end",
    "component_ordinal",
    "component_name",
    "strand",
    "blocks",
    "preceding_gap_bp",
]


def _key(block):
    """A strand-independent signature, including both hashes."""
    return (block.bp, *sorted((block.sha256, block.reverse_sha256)))


def _inventory(profile):
    by_record = defaultdict(list)
    for block in profile.blocks:
        by_record[block.ordinal].append(block)
    if len(by_record) != len(profile.records):
        raise ValueError("A record has no usable blocks")
    return by_record


def _locate(record, source, target, strand):
    """Every matched block must give the same offset, including across internal gaps."""
    if len(source) != len(target):
        return None
    offset = None
    for old, new in zip(source if strand == "+" else reversed(source), target):
        start = old.start if strand == "+" else record.bp - old.end
        shifted = new.start - start
        pair = (old.sha256, old.reverse_sha256)
        if strand == "-":
            pair = pair[::-1]
        if old.bp != new.bp or pair != (new.sha256, new.reverse_sha256):
            return None
        if offset is not None and shifted != offset:
            return None
        offset = shifted
    return offset


def place(assembly, components, members=None):
    """Place every component once or raise ValueError before writing anything.

    Both arguments must come from contig_evidence.read_profile. Extra N bases
    may separate components. Existing internal and terminal Ns must fit.
    Coordinates on the assembled records are zero-based and half-open.
    """
    if assembly.stats["min_gap"] != components.stats["min_gap"]:
        raise ValueError("Use the same minimum gap length for both profiles")
    target = _inventory(assembly)
    source = _inventory(components)
    if len(target) > len(source):
        raise ValueError("More assembled records than components")
    owners = {}
    for block in components.blocks:
        key = _key(block)
        if key in owners:
            raise ValueError("Repeated block prevents a unique placement")
        owners[key] = block.ordinal
    if len(assembly.blocks) != len(owners):
        raise ValueError("Different block counts")
    used = set()
    rows = []
    gaps = Counter()
    singletons = reversed_count = 0
    for record in assembly.records:
        blocks = target[record.ordinal]
        pos = boundary = 0
        while pos < len(blocks):
            ordinal = owners.get(_key(blocks[pos]))
            if ordinal is None or ordinal in used:
                raise ValueError("Missing, split or reused component")
            component = components.records[ordinal - 1]
            parts = source[ordinal]
            run = blocks[pos : pos + len(parts)]
            choices = []
            for strand in ("+", "-"):
                start = _locate(component, parts, run, strand)
                if start is not None:
                    choices.append((strand, start))
            if not choices:
                raise ValueError("Changed block order, content or internal gap")
            if len(choices) > 1:
                raise ValueError("Ambiguous component orientation")
            strand, start = choices[0]
            end = start + component.bp
            if start < boundary or (pos == 0 and start != 0):
                raise ValueError("Overlapping components or changed leading gap")
            gap = start - boundary
            if pos:
                gaps[gap] += 1
            elif len(run) == len(blocks):
                expected = component.sha256 if strand == "+" else component.reverse_sha256
                if record.sha256 != expected:
                    raise ValueError("Singleton whole-record digest differs")
                singletons += 1
            rows.append(
                (
                    record.ordinal,
                    record.name,
                    start,
                    end,
                    ordinal,
                    component.name,
                    strand,
                    len(parts),
                    gap,
                )
            )
            reversed_count += strand == "-"
            used.add(ordinal)
            boundary = end
            pos += len(parts)
        if boundary != record.bp:
            raise ValueError("Changed trailing gap")
    added = sum(length * count for length, count in gaps.items())
    if len(used) != len(source) or components.stats["bp"] + added != assembly.stats["bp"]:
        raise ValueError("Incomplete component or span accounting")
    if members is not None:
        writer = csv.writer(members, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        writer.writerows(rows)
    return {
        "result": "complete_component_placement",
        "check_performed": (
            "Matched unique uppercase block hashes in both orientations. "
            "Checked ordered positions, component edges, singleton hashes, "
            "single use of every component and the total assembly span."
        ),
        "assembled_records": len(target),
        "components": len(source),
        "blocks": len(owners),
        "joined_components": len(source) - singletons,
        "joined_records": len(target) - singletons,
        "singleton_records": singletons,
        "reversed_components": reversed_count,
        "added_gap_bp": added,
        "introduced_gaps_by_length": dict(gaps),
        "min_gap": assembly.stats["min_gap"],
    }
