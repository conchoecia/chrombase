"""Translate half-open intervals using a single documented chromosome AGP object."""

import csv
from dataclasses import dataclass


@dataclass(frozen=True)
class Component:
    record: str
    start: int
    end: int
    orientation: str


class Layout(dict):
    """Components indexed by record plus the length of the documented object."""

    def __init__(self, parts):
        super().__init__()
        self.length = 0
        self.aliases = {}
        for row in parts:
            record = row["record"]
            for field in ("record", "refseq_accession", "genbank_accession"):
                alias = row.get(field)
                if alias and self.aliases.setdefault(alias, record) != record:
                    raise ValueError(f"Conflicting sequence accession {alias}")


def placements(parts, agp, object_name):
    """Require complete oriented records, all components and only known-length gaps."""
    lengths = {p["record"]: int(p["length_bp"]) for p in parts}
    if len({(p["accession"], p["assembly_unit"], p["chromosome"]) for p in parts}) != 1:
        raise ValueError("Supply exactly one chromosome from one assembly unit")
    if len(lengths) != len(parts):
        raise ValueError("Repeated component")
    found = Layout(parts)
    end = number = 0
    for fields in csv.reader(agp, delimiter="\t"):
        if not fields or fields[0].startswith("#") or fields[0] != object_name:
            continue
        if len(fields) != 9:
            raise ValueError("AGP row must have nine columns")
        _, begin, stop, ordinal, kind, *extra = fields
        begin, stop, ordinal = int(begin) - 1, int(stop), int(ordinal)
        if begin != end or ordinal != number + 1 or stop <= begin:
            raise ValueError("Noncontiguous AGP object")
        end, number = stop, ordinal
        if kind == "N":
            if int(extra[0]) != stop - begin:
                raise ValueError("Inconsistent AGP gap length")
            continue
        if kind not in "ADFGOPW" or len(kind) != 1:
            raise ValueError("Unknown gap length or component type")
        component_id, low, high, strand = extra
        record = found.aliases.get(component_id)
        if record in found or (
            strand not in ("+", "-")
            or record not in lengths
            or int(low) != 1
            or int(high) != lengths[record]
            or stop - begin != lengths[record]
        ):
            raise ValueError("Incomplete, repeated or unoriented AGP component")
        found[record] = Component(record, begin, stop, strand)
    if set(found) != set(lengths):
        raise ValueError("Documented layout does not cover all deposited parts")
    found.length = end
    return found


def to_chromosome(component, start, end):
    if not 0 <= start < end <= component.end - component.start:
        raise ValueError("Record interval out of bounds")
    if component.orientation == "+":
        return component.start + start, component.start + end
    return component.end - end, component.end - start


def to_records(layout, start, end):
    """Return (record, start0, end0, orientation) segments, using None for gaps."""
    if not layout or not 0 <= start < end <= layout.length:
        raise ValueError("Chromosome interval out of bounds")
    result = []
    cursor = start
    for c in sorted(layout.values(), key=lambda v: v.start):
        lo, hi = max(start, c.start), min(end, c.end)
        if lo >= hi:
            continue
        if cursor < lo:
            result.append((None, cursor, lo, None))
        a, b = (
            (lo - c.start, hi - c.start)
            if c.orientation == "+"
            else (c.end - hi, c.end - lo)
        )
        result.append((c.record, a, b, c.orientation))
        cursor = hi
    if cursor < end:
        result.append((None, cursor, end, None))
    return result
