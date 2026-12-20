"""Test a published, explicit-gap .assembly layout against a product profile.

Hash the signed paths directly. Never write sequence, infer missing gaps or
change either assembly. This verifies a particular layout interpretation.
"""

from collections import Counter, defaultdict, deque, namedtuple
import csv
import hashlib
import re

from . import contig_evidence as ev

Piece = namedtuple("Piece", "source start bp")
Layout = namedtuple("Layout", "pieces spans paths used sha256")
GAP = re.compile(r"hic_gap(?:_\d+)?", re.IGNORECASE)
FIELDS = (
    "layout_path bp pieces gaps reverse_pieces status product_ordinal repeated_digest sha256".split()
)


def read_layout(stream):
    """Read serial component definitions, then signed, one-based paths in file order."""
    pieces = [None]
    spans = Counter()
    labels = set()
    paths = []
    used = set()
    digest = hashlib.sha256()
    for line in stream:
        digest.update(line)
        fields = line.decode("utf-8").split()
        if not fields:
            continue
        if fields[0].startswith(">"):
            if (
                paths
                or len(fields) != 3
                or fields[1] != str(len(pieces))
                or not re.fullmatch("[0-9]+", fields[2])
            ):
                raise ValueError("Expected consecutive component definitions before all paths")
            label = fields[0][1:]
            name = label.split(":::", 1)[0]
            bp = int(fields[2])
            if not name or label in labels or bp <= 0:
                raise ValueError("Invalid or repeated component label or nonpositive length")
            labels.add(label)
            if GAP.fullmatch(label):
                pieces.append(Piece(None, 0, bp))
                continue
            if name in spans and (pieces[-1].source != name or label == name or name in labels):
                raise ValueError("A split component needs adjacent, distinct fragment labels")
            pieces.append(Piece(name, spans[name], bp))
            spans[name] += bp
            continue
        if not all(re.fullmatch(r"[+-]?[0-9]+", field) for field in fields):
            raise ValueError("Invalid path index")
        path = tuple(map(int, fields))
        genomic = False
        for step in path:
            i = abs(step)
            if not 0 < i < len(pieces):
                raise ValueError("Unknown or zero path index")
            if pieces[i].source is None:
                continue  # A synthetic gap definition may be used more than once.
            if i in used:
                raise ValueError("A component interval occurs more than once")
            genomic = True
            used.add(i)
        if not genomic:
            raise ValueError("Path contains only synthetic gaps")
        paths.append(path)
    if not paths:
        raise ValueError("Layout contains no paths")
    return Layout(pieces, spans, paths, used, digest.hexdigest())


def _bind(layout, draft):
    """Bind by exact identifier. Check all widths, including unplaced fragments."""
    required = {layout.pieces[i].source for i in layout.used}
    sequences = {}
    seen = set()
    total = 0
    inventory = hashlib.sha256()
    for identifier, _, raw in ev.records(draft):
        name = identifier.decode("utf-8")
        if name in seen:
            raise ValueError("Duplicate draft record identifier")
        if GAP.fullmatch(name) or ":::" in name:
            raise ValueError("Draft identifier conflicts with layout syntax")
        seen.add(name)
        seq = raw.upper()
        if seq.translate(None, ev.ALPHABET):
            raise ValueError("Non-IUPAC DNA in draft")
        total += len(seq)
        inventory.update(identifier + b"\0" + hashlib.sha256(seq).digest())
        if name in layout.spans and len(seq) != layout.spans[name]:
            raise ValueError("Draft length disagrees with the sum of the component definitions")
        if name in required:
            sequences[name] = seq
    if layout.spans.keys() - seen:
        raise ValueError("Missing draft record for a component definition")
    return sequences, dict(
        draft_records=len(seen),
        draft_bp=total,
        draft_inventory_sha256=inventory.hexdigest(),
        draft_records_outside_layout=len(seen - layout.spans.keys()),
        unplaced_component_bp=sum(
            p.bp for i, p in enumerate(layout.pieces) if p and p.source and i not in layout.used
        ),
    )


def _hash_path(path, pieces, sequences):
    digest = hashlib.sha256()
    for step in path:
        name, start, bp = pieces[abs(step)]
        if name is None:
            while bp:
                size = min(bp, 1024 * 1024)
                digest.update(b"N" * size)
                bp -= size
        elif step > 0:
            digest.update(memoryview(sequences[name])[start : start + bp])
        else:
            section = sequences[name][start : start + bp]
            digest.update(section.translate(ev.COMPLEMENT)[::-1])
    return digest.hexdigest()


def verify(product, layout, draft, members=None):
    """Count product records once by span and forward digest, independent of names and order."""
    sequences, summary = _bind(layout, draft)
    inventory = hashlib.sha256()
    available = defaultdict(deque)
    widths = set()
    for record in product.records:
        available[record.bp, record.sha256].append(record.ordinal)
        inventory.update(f"{record.bp}\t{record.sha256}\n".encode("ascii"))
        widths.add(record.bp)
    writer = csv.writer(members, delimiter="\t", lineterminator="\n") if members is not None else None
    if writer:
        writer.writerow(FIELDS)
    repeated = {key for key, copies in available.items() if len(copies) > 1}
    matched = matched_bp = layout_bp = gap_bp = flipped = ambiguous = 0
    for n, path in enumerate(layout.paths, 1):
        gaps = reverse = bp = 0
        for step in path:
            piece = layout.pieces[abs(step)]
            bp += piece.bp
            if piece.source is None:
                gaps += 1
                gap_bp += piece.bp
            elif step < 0:
                reverse += 1
        layout_bp += bp
        flipped += reverse
        # Reject impossible widths before expanding a potentially large declared gap.
        sha = _hash_path(path, layout.pieces, sequences) if bp in widths else ""
        key = (bp, sha)
        ordinal = ""
        status = "no_matching_digest" if sha else "no_matching_length"
        if available.get(key):
            ordinal = available[key].popleft()
            matched += 1
            matched_bp += bp
            ambiguous += int(key in repeated)
            status = "matched"
        elif key in available:
            status = "copy_count_exceeded"
        if writer:
            writer.writerow(
                (n, bp, len(path) - gaps, gaps, reverse, status, ordinal, int(key in repeated), sha)
            )
    if writer:
        for (bp, sha), copies in available.items():
            for ordinal in copies:
                writer.writerow(("", bp, "", "", "", "product_only", ordinal, "", sha))
    complete = matched == len(layout.paths) == len(product.records)
    return dict(
        **summary,
        result="all_product_paths_verified" if complete else "incomplete_path_match",
        check_performed=(
            "Apply the stated intervals, signs and explicit N gaps. Compare whole forward "
            "SHA-256 digests and lengths to the product, consuming one copy per path."
        ),
        layout_sha256=layout.sha256,
        product_inventory_sha256=inventory.hexdigest(),
        paths=len(layout.paths),
        layout_bp=layout_bp,
        gap_bp=gap_bp,
        reversed_pieces=flipped,
        product_records=len(product.records),
        product_bp=sum(r.bp for r in product.records),
        matched=matched,
        matched_bp=matched_bp,
        repeated_product_matches=ambiguous,
        unmatched_paths=len(layout.paths) - matched,
        unmatched_product=len(product.records) - matched,
        scope="A verified path describes the product. Keep the draft as a separate assembly.",
    )
