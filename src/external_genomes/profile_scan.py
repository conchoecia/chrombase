"""Screen local assembly profiles without relying on taxon names or accession labels."""

import csv
from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import re

from . import contig_evidence as ev


FIELDS = (
    "left_id right_id left_sha256 right_sha256 left_bp right_bp left_records right_records "
    "left_blocks right_blocks forward_records_equal oriented_records_equal oriented_blocks_equal "
    "shared_large_records shared_record_bp shared_large_blocks shared_block_bp "
    "min_non_n min_gap window check_performed result"
).split()


def _file_hash(path):
    h = sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _inputs(manifest):
    """Bind each label to the entire evidence file, including the profiling parameters."""
    seen = set()
    with manifest.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t", strict=True)
        if next(reader, None) != ["id", "profile", "sha256"]:
            raise ValueError("The profile list needs id, profile and sha256 columns")
        for cells in reader:
            if len(cells) != 3:
                raise ValueError(f"Bad profile list row {reader.line_num}")
            label, filename, expected = cells
            if not label.strip() or label in seen or any(c in label for c in "\r\n\t"):
                raise ValueError(f"Each profile needs a distinct ID on row {reader.line_num}")
            seen.add(label)
            path = manifest.parent / Path(filename)
            if not re.fullmatch("[a-f0-9]{64}", expected) or _file_hash(path) != expected:
                raise ValueError(f"Profile checksum differs for {label}")
            yield label, expected, path
    if len(seen) < 2:
        raise ValueError("List at least two profiles")


def _signature(features, oriented):
    """Sorted fixed-width observations retain multiplicity and both strand digests."""
    items = []
    for feat in features:
        fwd, rev = feat.sha256, feat.reverse_sha256
        if oriented and fwd > rev:
            fwd, rev = rev, fwd
        items.append(
            feat.bp.to_bytes(8, "big") + feat.non_n.to_bytes(8, "big") + bytes.fromhex(fwd + rev)
        )
    items.sort()
    digest = sha256()
    for item in items:
        digest.update(item)
    return digest.digest()


def _add_profile(profile, name, large, signatures, minimum):
    if not profile.stats["non_n"]:
        return
    signatures["forward", _signature(profile.records, False)].append(name)
    signatures["oriented", _signature(profile.records, True)].append(name)
    signatures["blocks", _signature(profile.blocks, True)].append(name)
    for label, units in (("record", profile.records), ("block", profile.blocks)):
        counts = Counter(ev._key(x) for x in units if x.non_n >= minimum)
        for key, copies in counts.items():
            large[label, key].append((name, copies))


def _overlap(large, signatures):
    shared = defaultdict(Counter)
    for (mode, _), ids in signatures.items():
        for pair in combinations(sorted(ids), 2):
            shared[pair][mode] = 1
    for (kind, key), records in large.items():
        for (left, n), (right, m) in combinations(sorted(records), 2):
            hit = shared[left, right]
            copies = min(n, m)
            hit[kind + "_count"] += copies
            hit[kind + "_bp"] += copies * key[0]
    return shared


def _result(c):
    if c["forward"]:
        return "full_forward_candidate"
    if c["oriented"]:
        return "full_strand_candidate"
    if c["blocks"]:
        return "block_set_candidate"
    return "shared_record_or_block"


def scan(manifest, target, min_non_n=50000):
    """Emit leads for explicit pairwise checks. No release ID is assigned here."""
    if min_non_n <= 0:
        raise ValueError("Positive min-non-n required")
    large, signatures = defaultdict(list), defaultdict(list)
    profiles, checksums = {}, {}
    settings = None
    for name, expected, path in _inputs(manifest):
        profile = ev.read_profile(path)
        options = profile.stats["min_gap"], profile.stats["window"]
        if settings is not None and options != settings:
            raise ValueError("Use the same profiling parameters on all assemblies")
        settings = options
        checksums[name] = expected
        profiles[name] = profile.stats
        _add_profile(profile, name, large, signatures, min_non_n)
        del profile

    shared = _overlap(large, signatures)
    writer = csv.DictWriter(target, FIELDS, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for (left, right), c in sorted(shared.items()):
        a, b = profiles[left], profiles[right]
        writer.writerow(
            dict(
                left_id=left,
                right_id=right,
                left_sha256=checksums[left],
                right_sha256=checksums[right],
                left_bp=a["bp"],
                right_bp=b["bp"],
                left_records=a["records"],
                right_records=b["records"],
                left_blocks=a["blocks"],
                right_blocks=b["blocks"],
                forward_records_equal=c["forward"],
                oriented_records_equal=c["oriented"],
                oriented_blocks_equal=c["blocks"],
                shared_large_records=c["record_count"],
                shared_record_bp=c["record_bp"],
                shared_large_blocks=c["block_count"],
                shared_block_bp=c["block_bp"],
                min_non_n=min_non_n,
                min_gap=settings[0],
                window=settings[1],
                check_performed=(
                    "Compared complete SHA-256 multisets including lengths and multiplicity, "
                    "forward and allowing reverse complements. Counted shared records and blocks "
                    "above the inclusive non-N threshold in either orientation."
                ),
                result=_result(c),
            )
        )
    n = len(profiles)
    return dict(profiles=n, pairs=n * (n - 1) // 2, leads=len(shared), min_non_n=min_non_n)
